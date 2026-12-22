#!/usr/bin/env python3
"""Discover FASTQ inputs and benchmark seqtoid-pipelines sequentially."""
import argparse
import csv
import datetime as dt
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import time

EXT = re.compile(r"\.(?:fastq|fq)(?:\.gz|\.gzip)?$", re.I)
# Common separated mate tags, optionally followed by an Illumina chunk number.
MATE = re.compile(
    r"^(?P<base>.+?)(?P<sep>[_\.-])(?P<tag>r[12]|read[12]|[12])"
    r"(?P<chunk>[_\.-]\d{3})?$", re.I
)

def discover(root, recursive):
    files = sorted(
        (p for p in (root.rglob("*") if recursive else root.iterdir())
         if p.is_file() and EXT.search(p.name)),
        key=lambda p: str(p).casefold()
    )
    if not files:
        raise ValueError("No .fastq/.fq inputs (plain or gzip) found.")
    groups, singles, errors = {}, [], []
    for p in files:
        if not os.access(p, os.R_OK):
            errors.append("Unreadable input: " + str(p))
        stem = EXT.sub("", p.name)
        match = MATE.fullmatch(stem)
        relative_parent = str(p.parent.relative_to(root))
        if not match:
            singles.append((stem, p, None))
            continue
        base, sep, tag, chunk = (
            match["base"], match["sep"], match["tag"], match["chunk"] or ""
        )
        # Keep naming conventions separate; never guess between competing mates.
        family = re.sub("[12]$", "", tag.lower())
        key = (relative_parent, base.casefold(), sep, family, chunk.casefold())
        entry = groups.setdefault(key, {"base": base, "chunk": chunk, "mates": {}})
        mate = int(tag[-1])
        if mate in entry["mates"]:
            errors.append("Duplicate mate candidates: {} and {}".format(
                entry["mates"][mate], p))
        else:
            entry["mates"][mate] = p
    jobs = list(singles)
    for key, entry in groups.items():
        mates = entry["mates"]
        if set(mates) != {1, 2}:
            errors.append("Missing mate for tagged input: " + str(next(iter(mates.values()))))
            continue
        label = entry["base"] + entry["chunk"]
        jobs.append((label, mates[1], mates[2]))
    if errors:
        raise ValueError("\n".join(errors))
    labels = set()
    for label, _, _ in jobs:
        if label.casefold() in labels:
            raise ValueError("Duplicate sample name across inputs: " + label)
        labels.add(label.casefold())
    return sorted(jobs, key=lambda job: job[0].casefold())

def timestamp():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


# Set the default maximum reads per pipeline run here.
MAX_READS = 150_000_000

DEFAULT_ARGS = ['--module', 'short_read_mngs', '--threads', '112', '--use-smt', '--nvme-scratch', '/scratch', '--kallisto-index', '/scratch/refs/kallisto/human_ERCC.kallisto.idx', '--ercc-bowtie2-index', '/scratch/refs/bt2/ercc_bt2_index', '--host-bowtie2-index', '/scratch/refs/bt2/human_bt2_index', '--human-bowtie2-index', '/scratch/refs/bt2/human_bt2_index', '--host-mm2-index', '/scratch/refs/mm2/hg38.mmi', '--taxid-lineages-db', '/scratch/refs/taxid_lineage.bincode', '--acc2taxid-db', '/scratch/refs/accession2_taxid.fst', '--nt-db-size', '948086538397', '--diamond-db', '/scratch/refs/diamond/diamond_07_22_2026.dmnd', '--nt', '/scratch/refs/core_nt/core_nt.fa', '--nr', '/scratch/refs/nr_clean/nr_clean.fa', '--nt-offset-db', '/scratch/refs/core_nt/core_nt_index.fst', '--nr-offset-db', '/scratch/refs/nr_clean/nr_clean_index.fst', '--nt-info-tab', '/scratch/refs/core_nt/core_nt_info.tab', '--host-hisat2-index', '/scratch/refs/hisat2/human_hisat2_index', '--human-hisat2-index', '/scratch/refs/hisat2/human_hisat2_index', '--nt-split-dir', '/scratch/refs/core_nt/core_nt_split', '--mmseqs-db', '/scratch/refs/nr_clean/cpu/nrcleanDB', '--adapter-fasta', '/scratch/refs/fasta/adapters.fa', '--deuterostome-list', '/scratch/refs/filter/deuterostome_taxids.txt', '--taxon-blacklist', '/scratch/refs/filter/taxon_blacklist.txt', '--use-diamond', '-v', '--no-version-check']

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--continue-on-error", action="store_true")
    parser.add_argument("--pipeline", default="seqtoid-pipelines")
    parser.add_argument("--results-root", type=Path,
                        default=Path("/scratch/rust_benchmark"))
    parser.add_argument("--max-reads", type=int, default=MAX_READS,
                        help="Read limit passed to each pipeline run (default: %(default)s).")
    parser.add_argument("--threads", type=int, default=112)
    parser.add_argument("--nvme-scratch", default="/scratch")
    parser.add_argument("--no-smt", action="store_true")
    parser.add_argument("--pipeline-args-file", type=Path,
                        help="JSON array replacing ALL default pipeline arguments; do not include -i/-I.")
    opts = parser.parse_args()
    if opts.max_reads < 1:
        parser.error("--max-reads must be positive.")
    root = opts.input_dir.expanduser().resolve()
    if not root.is_dir():
        parser.error("Input directory does not exist: " + str(root))
    try:
        jobs = discover(root, opts.recursive)
    except ValueError as exc:
        parser.error(str(exc))
    common = list(DEFAULT_ARGS)
    if opts.pipeline_args_file:
        try:
            common = json.loads(opts.pipeline_args_file.read_text())
        except (OSError, ValueError) as exc:
            parser.error(str(exc))
        if not isinstance(common, list) or not all(isinstance(x, str) for x in common):
            parser.error("--pipeline-args-file must contain a JSON array of strings.")
        if any(x in ("-i", "-I") for x in common):
            parser.error("Input flags -i/-I are managed by discovery.")
    else:
        if opts.threads < 1:
            parser.error("--threads must be positive.")
        common[common.index("--threads") + 1] = str(opts.threads)
        common[common.index("--nvme-scratch") + 1] = opts.nvme_scratch
        if opts.no_smt:
            common.remove("--use-smt")

    # The benchmark option controls this limit even with a custom args file.
    filtered = []
    i = 0
    while i < len(common):
        if common[i] == "--max-reads":
            if i + 1 >= len(common):
                parser.error("--max-reads in pipeline arguments requires a value.")
            i += 2
        elif common[i].startswith("--max-reads="):
            i += 1
        else:
            filtered.append(common[i])
            i += 1
    common = filtered + ["--max-reads", str(opts.max_reads)]
    if any(x in ("-o", "--out") or x.startswith("--out=") or
           (x.startswith("-o") and not x.startswith("--")) for x in common):
        parser.error("Output paths are managed by the benchmark; remove -o/--out from custom arguments.")

    print("Discovered {} samples ({} paired, {} single).".format(
        len(jobs), sum(b is not None for _, a, b in jobs),
        sum(b is None for _, a, b in jobs)))
    for label, r1, r2 in jobs:
        print("{}\t{}\t{}{}".format(label, "paired" if r2 else "single",
                                    r1, "\t" + str(r2) if r2 else ""))
    if opts.dry_run:
        return 0
    executable = shutil.which(opts.pipeline)
    if not executable:
        parser.error("Pipeline executable not found: " + opts.pipeline)
    executable = str(Path(executable).resolve())
    results = opts.results_root.expanduser().resolve()
    results.mkdir(parents=True, exist_ok=True)
    # Write directly into RESULTS_ROOT/<sample>; never overwrite an existing run.
    for label, _, _ in jobs:
        if (results / label).exists():
            parser.error("Output already exists; choose a different --results-root: " + str(results / label))
    failed = False
    print("Benchmark results:", results, flush=True)
    timings = results / "timings.tsv"
    with timings.open("a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        if handle.tell() == 0:
            writer.writerow(["sample", "layout", "start_time", "end_time",
                             "elapsed_seconds", "exit_status"])
            handle.flush()
        for label, r1, r2 in jobs:
            run_dir = results / label
            run_dir.mkdir()
            cmd = [executable] + common + ["--out", str(run_dir), "-i", str(r1)]
            if r2 is not None:
                cmd += ["-I", str(r2)]
            print("\nRunning: {} ({})\nLogs: {}".format(
                label, "paired" if r2 else "single", run_dir), flush=True)
            start = timestamp()
            tick = time.monotonic()
            try:
                with (run_dir / "out.txt").open("wb") as out, \
                        (run_dir / "err.txt").open("wb") as err:
                    status = subprocess.call(cmd, cwd=str(run_dir),
                                             stdout=out, stderr=err)
            except OSError as exc:
                print("Launch/log error: " + str(exc), file=sys.stderr)
                return 1
            elapsed = round(time.monotonic() - tick)
            status = status if status >= 0 else 128 - status
            writer.writerow([label, "paired" if r2 else "single", start,
                             timestamp(), elapsed, status])
            handle.flush()
            print("Finished: {}\nElapsed: {} seconds\nStatus: {}".format(
                label, elapsed, status), flush=True)
            if status:
                failed = True
                if not opts.continue_on_error:
                    print("Stopping after failed sample. See:", run_dir / "err.txt")
                    return status
    print("Finished. Timings:", timings)
    return 1 if failed else 0

if __name__ == "__main__":
    sys.exit(main())
