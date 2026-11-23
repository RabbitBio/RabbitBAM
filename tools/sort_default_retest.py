#!/usr/bin/env python3
"""Run three independent sorts and three complete four-stage rounds on SWLS."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import statistics

import probe_nonhuman_d3 as probe
from markdup_optimized_retest import BENCH, SPECS as PRIOR


FIXED = {
    "D1": BENCH + "/D1_apps_current/apps_D1_n6_20261001_031800/out/fixmate.bam",
    "D2": BENCH + "/D2_apps_current/apps_D2_D3_workflows_n6_20261010_003937_D2/out/fixmate.bam",
    "D3": BENCH + "/ram_D3_mouse_probe_20261016_023500/out/full-fm_fc7f37cbc87a/fixmate.bam",
}
SOURCES = ("sort_default_retest.py", "probe_nonhuman_d3.py", "markdup_optimized_retest.py",
           "markdup_halo_metrics.py")


def configuration(dataset):
    return PRIOR["D2_external" if dataset == "D2" else dataset]


def build_plan(root, dataset):
    spec = configuration(dataset)
    ordering = "external" if dataset == "D2" else "memory"
    app = root + "/bin/RabbitBAM-MPI"
    plan = []

    def add(kind, stage, repeat, pool, check, arguments, cleanup=()):
        plan.append(dict(kind=kind, stage=stage, repeat=repeat, pool=pool, check=check,
                         label=f"{kind}_{stage}_r{repeat}", argv=[app] + arguments,
                         cleanup=list(cleanup)))

    def validate(stage, repeat, source, duplicates=False, cleanup=()):
        add("verify", stage, repeat, spec["verify_pool"],
            "duplicates" if duplicates else "sorted", ["stats", "--basic", "-i", source], cleanup)

    for repeat in (1, 2, 3):
        standalone = root + f"/out/sort_r{repeat}.bam"
        add("app", "sort", repeat, spec["pools"][2], ordering,
            ["sort", "-i", FIXED[dataset], "-o", standalone, "-m", spec["memories"][1],
             "--compress-level", "1"] + (["--no-dump"] if repeat > 1 else []))
        if repeat == 1:
            validate("app_sort", repeat, standalone)

        folder = root + f"/out/workflow_r{repeat}/"
        name, fixed, ordered, marked = (folder + x + ".bam" for x in
                                         ("name", "fixmate", "sort", "markdup"))
        add("workflow", "collate", repeat, spec["pools"][0], ordering,
            ["collate", "-i", spec["input"], "-o", name, "-n", "66", "-m", spec["memories"][0],
             "--compress-level", "1"])
        add("workflow", "fixmate", repeat, spec["pools"][1], "any",
            ["fixmate", "-i", name, "-o", fixed, "-m", "--compress-level", "1"])
        add("workflow", "sort", repeat, spec["pools"][2], ordering,
            ["sort", "-i", fixed, "-o", ordered, "-m", spec["memories"][1], "--compress-level", "1"])
        validate("workflow_sort", repeat, ordered)
        add("workflow", "markdup", repeat, spec["pools"][3], "markdup",
            ["markdup", "-i", ordered, "-o", marked, "-m", "8G", "--stream", "-l", "300",
             "--compress-level", "1"])
        validate("workflow_markdup", repeat, marked, True,
                 [name, fixed, ordered] + ([marked] if repeat > 1 else []))
    return plan


def accept(log, sample, spec):
    check = sample["check"]
    result = probe.metrics(log, 6, spec["records"], "sorted" if check == "duplicates" else check,
                           marked=spec["marked"])
    storage = probe.rank_lines(log, "ram-storage", 6)
    capacity = int(sample["pool"][:-1]) * 1024 ** 3
    if any(int(row["capacity"]) != capacity or int(row["peak"]) > capacity for row in storage):
        raise RuntimeError("incorrect RAM pool capacity or peak")
    if sample["kind"] != "verify" and (result["output_bytes"] == 0 or
                                       len({row["output_bytes"] for row in storage}) != 1):
        raise RuntimeError("missing or inconsistent complete RAM output")
    if check == "external" and (
            "selected mode=external" not in log or result["temp_read_bytes"] == 0 or
            result["temp_write_bytes"] == 0):
        raise RuntimeError("expected bounded external sorting or collation")
    if check == "duplicates" and not re.search(
            rf"^SN\treads duplicated:\t{spec['marked']}(?:\s|$)", log, re.M):
        raise RuntimeError("full reread duplicate total differs")
    if sample["stage"] == "sort":
        base, extra = divmod(spec["records"], 6)
        counts = re.findall(
            r"^\[rank (\d+)\] mode=\w+ .*?received_records=(\d+) samples=(\d+)", log, re.M)
        if ("MPI BAM sort splitters=exact" not in log or len(counts) != 6 or
                {int(r) for r, _, _ in counts} != set(range(6)) or
                any(int(n) != base + (int(r) < extra) or int(s) for r, n, s in counts)):
            raise RuntimeError("default exact partition did not balance record counts")
        selector = re.findall(r"^\[rank \d+\] extract=.*? sample=([\d.]+)", log, re.M)
        if len(selector) != 6:
            raise RuntimeError("missing splitter timing")
        result["splitter_max_s"] = max(map(float, selector))
    core = re.findall(r"^Complete the 4\.3 .* cost ([\d.]+)", log, re.M)
    if sample["kind"] != "verify" and len(core) != 1:
        raise RuntimeError("missing core timing")
    if core:
        result["core_s"] = float(core[0])
    return result


def summarize(rows):
    groups = {"app": [row for row in rows if row["kind"] == "app"], "workflow": []}
    for repeat in (1, 2, 3):
        stages = [row for row in rows if row["kind"] == "workflow" and row["repeat"] == repeat]
        checked = {row["stage"] for row in rows if row["kind"] == "verify" and row["repeat"] == repeat}
        if len(stages) == 4 and {"workflow_sort", "workflow_markdup"} <= checked:
            groups["workflow"].append(dict(repeat=repeat, stages=stages, **{
                key: sum(row[key] for row in stages) for key in ("processing_max_s", "e2e_max_s")
            }))
    medians = {group: {key: statistics.median(row[key] for row in samples)
                      for key in ("processing_max_s", "e2e_max_s")}
               for group, samples in groups.items() if len(samples) == 3}
    return dict(accepted=len(rows), medians=medians, **groups)


class Retest(probe.Probe):
    def initialize(self):
        spec = configuration(self.args.dataset)
        plan = build_plan(self.sw, self.args.dataset)
        source_dir = Path(__file__).resolve().parent
        fingerprints = {name: hashlib.sha256((source_dir / name).read_bytes()).hexdigest()
                        for name in SOURCES}
        input_info = probe.remote(self.args.swls, ["stat", "-c", "%n %s %Y", spec["input"],
                                                   FIXED[self.args.dataset]])
        config = dict(dataset=self.args.dataset, ranks=6, plan=plan, queue=self.args.queue,
                      binary=self.args.binary, sha256=self.args.sha256, scripts=fingerprints,
                      inputs=input_info, records=spec["records"], expected_duplicates=spec["marked"])
        path = self.root / "plan.json"
        destination = self.sw + "/bin/RabbitBAM-MPI"
        if probe.remote(self.args.swls, ["sha256sum", self.args.binary]).split()[0] != self.args.sha256:
            raise RuntimeError("source binary checksum mismatch")
        if self.args.resume:
            if json.loads(path.read_text()) != config:
                raise RuntimeError("frozen plan, input or binary changed")
        else:
            if path.exists():
                raise RuntimeError("use a fresh root or --resume")
            probe.remote(self.args.swls, ["mkdir", self.sw])
            probe.remote(self.args.swls, ["mkdir", "-p"] + [
                self.sw + "/" + name for name in ("bin", "logs", "sessions", "scripts",
                                                  "out/workflow_r1", "out/workflow_r2", "out/workflow_r3")])
            probe.remote(self.args.swls, ["cp", "-p", self.args.binary, destination])
            path.write_text(json.dumps(config, indent=2) + "\n")
            probe.copy(str(path), self.args.swls + ":" + self.sw + "/plan.json")
            for name in SOURCES:
                probe.copy(str(source_dir / name), self.args.swls + ":" + self.sw + "/scripts/")
        if probe.remote(self.args.swls, ["sha256sum", destination]).split()[0] != self.args.sha256:
            raise RuntimeError("frozen copy checksum mismatch")
        self.state("CONFIGURATION_FROZEN", planned=len(plan))
        return plan

    def execute(self):
        spec = configuration(self.args.dataset)
        plan = self.initialize()
        rows = []
        for sample in plan:
            check = "sorted" if sample["check"] == "duplicates" else sample["check"]
            self.run(sample["label"], sample["pool"], sample["argv"], spec, check)
            log = (self.root / "logs" / (sample["label"] + ".log")).read_text()
            with (self.root / "results.tsv").open() as stream:
                accepted = next(row for row in csv.DictReader(stream, delimiter="\t")
                                if row["label"] == sample["label"])
            result = accept(log, sample, spec)
            rows.append(dict(kind=sample["kind"], stage=sample["stage"], repeat=sample["repeat"],
                             label=sample["label"], job=accepted["job"], **result))
            summary = summarize(rows)
            for filename, content in (("accepted_samples.json", rows), ("summary.json", summary)):
                (self.root / filename).write_text(json.dumps(content, indent=2) + "\n")
            if sample["cleanup"]:
                prefix = self.sw + f"/out/workflow_r{sample['repeat']}/"
                if any(not p.startswith(prefix) or "/../" in p for p in sample["cleanup"]):
                    raise RuntimeError("unsafe cleanup path")
                probe.remote(self.args.swls, ["rm", "-f", "--"] + sample["cleanup"])
            self.state("SAMPLE_ACCEPTED", label=sample["label"], job=accepted["job"],
                       accepted=len(rows), planned=len(plan))
        if len(summary["medians"]) != 2 or len(rows) != len(plan):
            raise RuntimeError("incomplete series")
        self.state("COMPLETE", accepted=len(rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--dataset", choices=FIXED, required=True)
    parser.add_argument("--binary", required=True, help="absolute path on SWLS")
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--swls", default="swls")
    parser.add_argument("--queue", choices=("q_share", "q_swtofs"), default="q_swtofs")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    args.retry_no_start = False
    args.poll_seconds = 20
    args.job_prefix = f"sortdefault_{args.dataset}_"
    retest = Retest(args)
    try:
        retest.execute()
    except Exception as error:
        retest.state("FAILED", job=retest.current_job, error=str(error))
        raise


if __name__ == "__main__":
    main()
