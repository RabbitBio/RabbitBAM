#!/usr/bin/env python3
"""Focused tests for fixed commands, workflow accounting, and resource gates."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import Mock, patch

import bench_samtools_stability_retest as driver


class StabilityTests(unittest.TestCase):
    def test_new_driver_initializes_with_its_cli_arguments(self):
        with tempfile.TemporaryDirectory() as folder:
            args = argparse.Namespace(root=str(Path(folder) / "run"), data="/data",
                                      samtools="samtools", libdeflate="/lib", reference_root="/reference",
                                      resource_wait_seconds=1800)
            with patch.object(driver.base.Benchmark, "record_environment"):
                bench = driver.StabilityBenchmark(args)
            try:
                self.assertTrue(args.workflows)
                self.assertEqual(bench.plan["measured_commands"], 36)
                self.assertFalse(bench.plan["thread_search"])
            finally:
                bench.writer_file.close()
                bench.lock.close()

    def bench(self, root):
        bench = driver.StabilityBenchmark.__new__(driver.StabilityBenchmark)
        bench.root = Path(root)
        bench.args = argparse.Namespace(samtools="samtools", data="/data", resource_wait_seconds=10)
        for dataset, config in driver.CONFIG.items():
            driver.base.DATASETS[dataset] = config.copy()
        bench.selected = {(d, app): n for d, cfg in driver.CONFIG.items()
                          for app, n in cfg["threads"].items()}
        return bench

    def test_original_command_settings(self):
        bench = self.bench("/bench")
        for dataset, memory in (("D1", "7864M"), ("D2", "512M"), ("D3", "774M")):
            command = bench.command(dataset, "sort", bench.selected[(dataset, "sort")], "out", "tmp")
            self.assertEqual(command[command.index("-m") + 1], memory)
        self.assertIn("D3-mouse-SRR7768905", str(bench.input("D3")))
        self.assertEqual(bench.selected[("D1", "collate")], 127)
        self.assertEqual(bench.selected[("D3", "collate")], 96)
        self.assertEqual(len(driver.STANDALONE) * 3 + 2 * 3 * 4, 36)

    def test_sort_modes(self):
        with tempfile.TemporaryDirectory() as folder:
            bench = self.bench(folder)
            stderr = Path(folder) / "stderr"
            stderr.write_text("[bam_sort_core] merging from 0 files and 25 in-memory blocks...\n")
            bench.check_sort("D1", stderr)
            bench.check_sort("D3", stderr)
            with self.assertRaises(RuntimeError):
                bench.check_sort("D2", stderr)
            stderr.write_text("[bam_sort_core] merging from 2 files and 97 in-memory blocks...\n")
            bench.check_sort("D2", stderr)
            stderr.write_text("")
            with self.assertRaises(RuntimeError):
                bench.check_sort("D1", stderr)

    def test_resource_gate_requires_quiet_samples_and_has_deadline(self):
        bench = self.bench("/bench")
        bench.log = Mock()
        bench.disk_sectors = Mock(return_value=0)
        usage = argparse.Namespace(free=500 * driver.base.GIB)
        with patch.object(driver.shutil, "disk_usage", return_value=usage), \
                patch.object(driver.base, "memory_available", return_value=200 * driver.base.GIB), \
                patch.object(driver.os, "getloadavg", return_value=(0, 0, 0)), \
                patch.object(driver.time, "sleep"), \
                patch.object(driver, "current_cpu_busy", side_effect=[0.2, 0, 0, 0]) as busy:
            bench.wait_resources()
            self.assertEqual(busy.call_count, 4)
        bench.args.resource_wait_seconds = 0
        with patch.object(driver.shutil, "disk_usage", return_value=usage), \
                patch.object(driver.base, "memory_available", return_value=200 * driver.base.GIB), \
                patch.object(driver.os, "getloadavg", return_value=(130, 100, 80)), \
                patch.object(driver.time, "sleep"), \
                patch.object(driver, "current_cpu_busy", return_value=0.98):
            with self.assertRaises(RuntimeError):
                bench.wait_resources()

    def test_real_workflow_inputs_and_command_sum(self):
        with tempfile.TemporaryDirectory() as folder:
            bench = self.bench(folder)
            for name in ("logs", "work", "tmp"):
                (bench.root / name).mkdir()
            bench.wait_resources = Mock()
            bench.warm_input = Mock()
            bench.log = Mock()
            bench.validate = Mock(return_value=driver.CONFIG["D1"]["records"])
            bench.record_command = Mock()
            bench.writer = Mock()
            bench.writer_file = Mock()
            bench.rows = []
            bench.workflow_rows = []
            bench.env = {}
            commands = []

            def measured(label, command, stdout):
                commands.append(command)
                out = Path(command[command.index("-o") + 1]) if "-o" in command else Path(command[-1])
                out.write_bytes(b"test")
                stderr = bench.root / "logs" / (label + ".stderr")
                stderr.write_text("[bam_sort_core] merging from 0 files and 25 in-memory blocks...\n")
                return {"wall_s": str(len(commands))}, None, stderr

            def validate_duplicates(command, stdout, **kwargs):
                stdout.write("50084605 + 0 duplicates\n")

            bench.measured = measured
            with patch.object(driver.subprocess, "run", side_effect=validate_duplicates):
                bench.workflow("D1", 1)
            for index in range(1, 4):
                expected = bench.root / "work" / "workflow.D1.r1" / (driver.STAGES[index - 1] + ".bam")
                actual = commands[index][-1] if index == 2 else commands[index][-2]
                self.assertEqual(actual, str(expected))
            result = json.loads((bench.root / "logs" / "workflow.D1.r1.json").read_text())
            self.assertEqual(result["command_wall_sum_s"], 10)
            self.assertEqual(result["stages"], dict(zip(driver.STAGES, [1, 2, 3, 4])))
            self.assertEqual(float(bench.rows[0]["wall_s"]), 10)
            self.assertFalse(list((bench.root / "work").iterdir()))

    def test_summary_keeps_slow_samples(self):
        result = driver.summarize([165.47, 144.60, 227.27])
        self.assertEqual(result["median_s"], 165.47)
        self.assertEqual(result["max_s"], 227.27)
        self.assertAlmostEqual(result["relative_range_pct"], 49.960717, places=5)

    @unittest.skipUnless(os.environ.get("SAMTOOLS_TEST_BINARY"), "requires a real SAMtools binary")
    def test_real_samtools_four_stage_smoke(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            for name in ("logs", "work", "tmp"):
                (root / name).mkdir()
            binary = os.environ["SAMTOOLS_TEST_BINARY"]
            source = root / "data" / "fixture" / "initial" / "fixture.coordinate.bam"
            source.parent.mkdir(parents=True)
            sam = root / "input.sam"
            sam.write_text("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n" +
                           "q1\t99\tchr1\t101\t60\t4M\t=\t151\t54\tACGT\tIIII\n" +
                           "q2\t99\tchr1\t121\t60\t4M\t=\t171\t54\tACGT\tIIII\n" +
                           "q1\t147\tchr1\t151\t60\t4M\t=\t101\t-54\tACGT\tIIII\n" +
                           "q2\t147\tchr1\t171\t60\t4M\t=\t121\t-54\tACGT\tIIII\n")
            subprocess.run([binary, "view", "--no-PG", "-O", "BAM,level=1", "-o", str(source), str(sam)], check=True)
            bench = self.bench(root)
            bench.args.samtools, bench.args.data = binary, str(root / "data")
            bench.selected = {("D1", app): 1 for app in driver.STAGES}
            bench.env = os.environ.copy()
            bench.rows, bench.workflow_rows = [], []
            bench.writer, bench.writer_file = Mock(), Mock()
            bench.wait_resources, bench.warm_input = Mock(), Mock()
            # A four-record, single-thread sort does not enter the merge path.
            bench.check_sort = Mock()
            smoke = dict(driver.CONFIG["D1"], label="fixture", records=4, duplicates=0, sort_mib=16)
            with patch.dict(driver.CONFIG, {"D1": smoke}), patch.dict(driver.base.DATASETS, {"D1": smoke}):
                bench.workflow("D1", 1)
            result = bench.workflow_rows[0]
            self.assertEqual(result["records_checked"], 4)
            self.assertEqual(result["duplicates_checked"], 0)
            self.assertEqual(result["command_wall_sum_s"], sum(result["stages"].values()))
            self.assertFalse(list((root / "work").iterdir()))


if __name__ == "__main__":
    unittest.main()
