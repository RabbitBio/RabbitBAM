#!/usr/bin/env python3
"""Recheck fixed SAMtools configurations and real workflows on an idle A4."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import time

import bench_samtools_a4_retune as base
from bench_samtools_d3_mouse import current_cpu_busy


STAGES = ("collate", "fixmate", "sort", "markdup")
CONFIG = {
    "D1": dict(label="D1-WES-9G", bytes=9891133304, records=177798571,
               sort_mib=188736, available_gib=96, duplicates=50084605,
               sha256="b7bc9220bc5e7051b51b758e7018907644b8ba323d67dec82e63acd2c80bb046",
               threads=dict(collate=127, fixmate=96, sort=24, markdup=127)),
    "D2": dict(label="D2-WGS-25G", bytes=35255807945, records=365079492,
               sort_mib=49152, available_gib=64, duplicates=8894488,
               sha256="1cbe4e17224d89ef331aeaa655835a0ec467ac94cf89511ddb07e6e9c5d041a6",
               threads=dict(collate=127, fixmate=127, sort=96, markdup=24)),
    "D3": dict(label="D3-mouse-SRR7768905", bytes=14613289720, records=165373770,
               sort_mib=98304, available_gib=112, duplicates=33171753,
               sha256="472593083f7e98acb40a84ec917341adb9578a64a89bf5b0ecc3c1669a83dc8c",
               threads=dict(collate=96, fixmate=127, sort=127, markdup=24)),
}
STANDALONE = (("D1", "sort"), ("D3", "sort"),
              ("D2", "sort"), ("D2", "collate"))
OLD_MEDIANS = {("D1", "sort"): 165.47, ("D3", "sort"): 163.51,
               ("D2", "sort"): 520.79, ("D2", "collate"): 439.30,
               ("D1", "workflow"): 597.46, ("D3", "workflow"): 585.49}
SAMTOOLS_SHA256 = "17ecff55156bfd56c73c1b77a2f85165fd79610610b4d0e6ada6b1ef79e6aba6"


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def summarize(values):
    median = statistics.median(values)
    return dict(samples_s=values, median_s=median, min_s=min(values), max_s=max(values),
                relative_range_pct=100 * (max(values) - min(values)) / median)


class StabilityBenchmark(base.Benchmark):
    def __init__(self, args):
        args.workflows = True
        for dataset, config in CONFIG.items():
            base.DATASETS[dataset] = config.copy()
            base.SORT_AVAILABLE_GIB[dataset] = config["available_gib"]
        super().__init__(args)
        self.selected = {(dataset, app): threads
                         for dataset, config in CONFIG.items()
                         for app, threads in config["threads"].items()}
        self.references = {}
        self.workflow_rows = []
        self.frozen = {}
        self.monitor = None
        self.plan = dict(
            datasets=CONFIG, standalone=STANDALONE, workflows=["D1", "D3"], repeats=3,
            measured_commands=36, thread_search=False,
            timing="GNU time process wall; workflow total=sum of four command walls",
            storage="buffered NVMe, compression level 1; no cache dropping or extra fsync",
            cache="complete buffered pre-read before each standalone or whole workflow; no pre-read between workflow stages",
            inputs="original coordinate BAM SHA-256 checked; standalone sort uses retained validated fixmate references",
            input_limitation="historical standalone prepared files were removed; retained references are not claimed byte-identical to them",
            reference_root=str(args.reference_root), resource_wait_seconds=args.resource_wait_seconds,
            guard="three quiet samples: CPU busy<=5%, load1<8, disk activity<=10MiB/s; per-case RAM and disk gates",
            workflow_guard="gate before a whole workflow; do not insert resource waits between its stages",
            samples="retain all successful samples, including slow ones; do not mix with historical runs",
            previous_medians_s={"/".join(k): v for k, v in OLD_MEDIANS.items()})
        (self.root / "plan.json").write_text(json.dumps(self.plan, indent=2) + "\n")

    def freeze(self):
        paths = [Path(self.args.samtools), Path(__file__), Path(base.__file__),
                 Path(__file__).with_name("bench_samtools_d3_mouse.py"),
                 Path(self.args.libdeflate) / "libdeflate.so.0"]
        self.frozen = {str(path.resolve()): sha256(path) for path in paths}
        if sha256(self.args.samtools) != SAMTOOLS_SHA256:
            raise RuntimeError("SAMtools binary differs from the historical executable")
        (self.root / "frozen.json").write_text(json.dumps(self.frozen, indent=2) + "\n")

    def verify_frozen(self):
        for path, expected in self.frozen.items():
            if sha256(path) != expected:
                raise RuntimeError("frozen dependency changed: " + path)

    @staticmethod
    def disk_sectors():
        for line in Path("/proc/diskstats").read_text().splitlines():
            fields = line.split()
            if fields[2] == "nvme1n1":
                return int(fields[5]) + int(fields[9])
        raise RuntimeError("NVMe activity counters unavailable")

    def wait_resources(self, disk_bytes=200 * base.GIB, memory_bytes=16 * base.GIB):
        deadline = time.monotonic() + self.args.resource_wait_seconds
        quiet = 0
        while True:
            sectors = self.disk_sectors()
            begin = time.monotonic()
            busy = current_cpu_busy()
            time.sleep(1.5)
            elapsed = time.monotonic() - begin
            rate = (self.disk_sectors() - sectors) * 512 / max(elapsed, 0.001)
            free = shutil.disk_usage(str(self.root)).free
            available = base.memory_available()
            load = os.getloadavg()[0]
            if free < disk_bytes:
                raise RuntimeError("insufficient disk space: {} < {}".format(free, disk_bytes))
            ready = available >= memory_bytes and load < 8 and busy <= 0.05 and rate <= 10 * 1024 ** 2
            quiet = quiet + 1 if ready else 0
            if quiet >= 3:
                return
            if time.monotonic() >= deadline:
                raise RuntimeError("resource wait exceeded its deadline")
            if not ready:
                self.log("WAIT_RESOURCES cpu_busy={:.3f} load1={:.2f} io_MiB_s={:.2f} available_GiB={:.1f}".format(
                    busy, load, rate / 1024 ** 2, available / base.GIB))
                time.sleep(15)

    def preflight(self):
        self.freeze()
        identities = {}
        for dataset, config in CONFIG.items():
            self.wait_resources()
            self.log("VERIFY_INPUT " + dataset)
            original = self.input(dataset)
            if original.stat().st_size != config["bytes"] or sha256(original) != config["sha256"]:
                raise RuntimeError("original BAM identity mismatch: " + dataset)
            metadata_path = Path(self.args.reference_root) / dataset / "READY.json"
            metadata = json.loads(metadata_path.read_text())
            if metadata["input_sha256"] != config["sha256"]:
                raise RuntimeError("retained reference has a different original input")
            info = metadata["stages"]["fixmate"]
            reference = Path(info["output"])
            if reference.stat().st_size != info["bytes"] or sha256(reference) != info["output_sha256"]:
                raise RuntimeError("retained fixmate identity mismatch: " + dataset)
            if info["digest"]["records"] != config["records"]:
                raise RuntimeError("retained fixmate record count mismatch")
            self.references[dataset] = reference
            identities[dataset] = dict(original=str(original), original_sha256=config["sha256"],
                                       reference=info, metadata=str(metadata_path),
                                       metadata_sha256=sha256(metadata_path))
            self.validate(original)
            self.validate(reference)
        (self.root / "input_identities.json").write_text(json.dumps(identities, indent=2) + "\n")
        self.log("PREFLIGHT_COMPLETE")

    def prepare(self, dataset, app):
        if app != "sort":
            return
        folder = self.root / "prepared" / dataset
        folder.mkdir(exist_ok=True)
        link = folder / "fixmate.bam"
        if not link.exists():
            link.symlink_to(self.references[dataset])

    def check_sort(self, dataset, stderr):
        match = re.search(r"merging from (\d+) files", stderr.read_text())
        if not match:
            raise RuntimeError("missing sort run-count report: " + str(stderr))
        runs = int(match.group(1))
        expected = 2 if dataset == "D2" else 0
        if runs != expected:
            raise RuntimeError("unexpected sort runs: {} != {} on {}".format(runs, expected, dataset))

    def warm_input(self, dataset, app):
        path = self.references[dataset] if app == "sort" else self.input(dataset)
        self.log("BUFFERED_PREREAD " + str(path))
        with path.open("rb") as stream:
            while stream.read(8 << 20):
                pass

    def validate(self, path, full_count=False, expected=None):
        count = super().validate(path, full_count, expected)
        if full_count and (".sort." in path.name or path.name == "markdup.bam"):
            report = self.root / "logs" / (path.stem + ".validation.stats")
            command = [self.args.samtools, "stats", "-@", "8", str(path)]
            self.record_command("coordinate-order validation (outside timing)", command)
            with report.open("w") as output:
                subprocess.run(command, stdout=output, env=self.env, check=True)
            if not re.search(r"^SN\tis sorted:\t1(?:\s|$)", report.read_text(), re.M):
                raise RuntimeError("coordinate-order validation failed: " + str(path))
        return count

    def workflow(self, dataset, repeat):
        label = "workflow.{}.r{}".format(dataset, repeat)
        directory = self.root / "work" / label
        directory.mkdir()
        paths = [self.input(dataset)] + [directory / (app + ".bam") for app in STAGES]
        self.wait_resources(memory_bytes=CONFIG[dataset]["available_gib"] * base.GIB)
        self.warm_input(dataset, "workflow")
        start = time.monotonic()
        times = []
        for index, app in enumerate(STAGES):
            command = self.command(dataset, app, self.selected[(dataset, app)], paths[index + 1],
                                   self.root / "tmp" / (label + "." + app), input_path=paths[index])
            timing, _, stderr = self.measured(label + "." + app, command,
                                              self.root / "logs" / (label + "." + app + ".stdout"))
            if app == "sort":
                self.check_sort(dataset, stderr)
            times.append(float(timing["wall_s"]))
            if index:
                paths[index].unlink()
        runner_wall = time.monotonic() - start
        checked = self.validate(paths[-1], True, CONFIG[dataset]["records"])
        validation = self.root / "logs" / (label + ".flagstat")
        command = [self.args.samtools, "flagstat", "-@", "24", str(paths[-1])]
        self.record_command(label + " duplicate-count validation (outside timing)", command)
        with validation.open("w") as output:
            subprocess.run(command, stdout=output, env=self.env, check=True)
        match = re.search(r"^(\d+) \+ (\d+) duplicates(?:\s|$)", validation.read_text(), re.M)
        if not match or sum(map(int, match.groups())) != CONFIG[dataset]["duplicates"]:
            raise RuntimeError("workflow duplicate count mismatch")
        total = sum(times)
        detail = dict(dataset=dataset, repeat=repeat, stages=dict(zip(STAGES, times)),
                      command_wall_sum_s=total, runner_wall_s=runner_wall, records_checked=checked,
                      duplicates_checked=CONFIG[dataset]["duplicates"], output_bytes=paths[-1].stat().st_size)
        (self.root / "logs" / (label + ".json")).write_text(json.dumps(detail, indent=2) + "\n")
        self.workflow_rows.append(detail)
        with (self.root / "workflows.jsonl").open("a") as output:
            output.write(json.dumps(detail) + "\n")
        row = dict(phase="workflow", dataset=dataset, app="workflow", threads="/".join(
            str(self.selected[(dataset, app)]) for app in STAGES), repeat=repeat,
            wall_s="{:.6f}".format(total), output_bytes=detail["output_bytes"],
            records_checked=checked, log=str(self.root / "logs" / (label + ".json")))
        self.writer.writerow(row)
        self.writer_file.flush()
        self.rows.append(row)
        paths[-1].unlink()
        directory.rmdir()
        self.log("DONE {} command_wall_sum_s={:.2f}".format(label, total))

    def report(self):
        summaries = []
        for dataset, app in list(STANDALONE) + [("D1", "workflow"), ("D3", "workflow")]:
            values = [float(row["wall_s"]) for row in self.rows
                      if row["dataset"] == dataset and row["app"] == app]
            if not values:
                continue
            result = dict(dataset=dataset, app=app, **summarize(values))
            result["historical_median_s"] = OLD_MEDIANS[(dataset, app)]
            result["median_change_pct"] = 100 * (result["median_s"] / result["historical_median_s"] - 1)
            result["complete"] = len(values) == 3
            if app == "workflow":
                result["stages"] = {stage: summarize([row["stages"][stage] for row in self.workflow_rows
                                                      if row["dataset"] == dataset]) for stage in STAGES}
            summaries.append(result)
        temporary = self.root / "summary.tmp"
        temporary.write_text(json.dumps(summaries, indent=2) + "\n")
        temporary.replace(self.root / "summary.json")

    def run(self):
        self.preflight()
        with (self.root / "vmstat.log").open("w") as output:
            self.monitor = subprocess.Popen(["vmstat", "10"], stdout=output)
            try:
                for repeat in (1, 2, 3):
                    order = STANDALONE if repeat != 2 else tuple(reversed(STANDALONE))
                    for dataset, app in order:
                        self.wait_resources(memory_bytes=base.required_memory(dataset, app))
                        self.warm_input(dataset, app)
                        self.run_app(dataset, app, self.selected[(dataset, app)], "confirm", repeat)
                        self.report()
                for repeat in (1, 2, 3):
                    for dataset in (("D1", "D3") if repeat != 2 else ("D3", "D1")):
                        self.workflow(dataset, repeat)
                        self.report()
                self.verify_frozen()
                self.log("COMPLETE")
                (self.root / "ALL_DONE").touch()
            finally:
                self.monitor.terminate()
                self.monitor.wait()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True)
    parser.add_argument("--data", default="/home/bigssd/wzs_data")
    parser.add_argument("--reference-root", default="/home/bigssd/wzs_data/samtools_bench/same_input_correctness_20261109")
    parser.add_argument("--samtools", default="/home/user_home/wzs/software/samtools-1.20/bin/samtools")
    parser.add_argument("--libdeflate", default="/home/user_home/wzs/software/libdeflate-1.20/lib64")
    parser.add_argument("--resource-wait-seconds", type=int, default=1800)
    args = parser.parse_args()
    if args.resource_wait_seconds < 0:
        parser.error("resource wait must be nonnegative")
    bench = None
    try:
        bench = StabilityBenchmark(args)
        bench.run()
    except Exception as error:
        if bench:
            bench.log("FAILED " + str(error))
            (bench.root / "FAILED").write_text(str(error) + "\n")
        raise
    finally:
        if bench:
            bench.writer_file.close()
            bench.lock.close()


if __name__ == "__main__":
    main()
