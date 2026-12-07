#!/usr/bin/env python3
"""Discover FASTQ inputs and benchmark the existing WDL workflow sequentially."""
import argparse
import csv
import datetime as dt
import json
import os
from pathlib import Path
import re
import shlex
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
            singles.append((str(p.relative_to(root)), p, None))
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
        label = str(Path(key[0]) / (entry["base"] + entry["chunk"]))
        jobs.append((label, mates[1], mates[2]))
    if errors:
        raise ValueError("\n".join(errors))
    return sorted(jobs, key=lambda job: job[0].casefold())

def timestamp():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_dir", type=Path)
    parser.add_argument("--recursive", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--continue-on-error", action="store_true")
    parser.add_argument("--no-sudo", action="store_true")
    parser.add_argument("--miniwdl", default="/home/ec2-user/venv-seqtoid/bin/miniwdl")
    parser.add_argument("--wdl", type=Path, default=Path(
        "/home/ec2-user/programs/seqtoid-workflows/workflows/short-read-mngs/local_driver.wdl"))
    parser.add_argument("--config", type=Path, default=Path(
        "/home/ec2-user/programs/seqtoid-workflows/workflows/short-read-mngs/test/local_test.yml"))
    parser.add_argument("--docker-image", default="seqtoid-short-read-mngs:main")
    parser.add_argument("--results-root", type=Path, default=Path("/data/wdl_benchmark"))
    parser.add_argument("--work-root", type=Path, default=Path("/scratch/miniwdl"))
    args = parser.parse_args()
    root = args.input_dir.expanduser().resolve()
    if not root.is_dir():
        parser.error("Input directory does not exist: " + str(root))
    try:
        jobs = discover(root, args.recursive)
    except ValueError as exc:
        parser.error(str(exc))

    print("Discovered {} samples ({} paired, {} single).".format(
        len(jobs), sum(b is not None for _, a, b in jobs),
        sum(b is None for _, a, b in jobs)))
    for label, r1, r2 in jobs:
        print("{}\t{}\t{}{}".format(
            label, "paired" if r2 else "single", r1,
            "\t" + str(r2) if r2 else ""))
    if args.dry_run:
        return 0

    for p in (args.wdl, args.config):
        if not p.is_file():
            parser.error("Missing file: " + str(p))
    args.results_root.mkdir(parents=True, exist_ok=True)
    batch = Path(tempfile.mkdtemp(
        prefix="run_" + dt.datetime.now().strftime("%Y%m%d_%H%M%S") + "_",
        dir=str(args.results_root.resolve())))
    work = args.work_root.expanduser().resolve() / batch.name
    print("Benchmark logs and timings:", batch, flush=True)
    print("Pipeline run directories:", work, flush=True)

    manifest = []
    failed = False
    with (batch / "timings.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "layout", "start_time", "end_time",
                         "elapsed_seconds", "exit_status"])
        handle.flush()
        for index, (label, r1, r2) in enumerate(jobs, 1):
            # Prefix avoids collisions after sanitizing names or across subdirectories.
            safe = "{:03d}_{}".format(index, re.sub(r"[^A-Za-z0-9_.-]", "_", label))
            run_dir = work / safe
            log = batch / (safe + ".log")
            cmd = ([] if args.no_sudo else ["sudo", "-n"]) + [
                args.miniwdl, "run", "--dir", str(run_dir), str(args.wdl.resolve()),
                "docker_image_id=" + args.docker_image, "fastqs_0=" + str(r1)]
            if r2 is not None:
                cmd.append("fastqs_1=" + str(r2))
            cmd += ["-i", str(args.config.resolve()), "--verbose", "--error-json"]
            record = dict(sample=label, r1=str(r1), r2=str(r2) if r2 else None,
                          run_dir=str(run_dir), log=str(log), command=cmd)
            manifest.append(record)
            (batch / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
            (batch / (safe + ".command.sh")).write_text(
                "#!/usr/bin/env bash\n" + " ".join(shlex.quote(x) for x in cmd) + "\n")
            print("\nRunning: {} ({})\nLog: {}".format(
                label, "paired" if r2 else "single", log), flush=True)
            start = timestamp()
            tick = time.monotonic()
            try:
                # Binary copying preserves logs without decoding or buffering whole lines.
                with log.open("wb") as output:
                    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                            stderr=subprocess.STDOUT)
                    try:
                        while True:
                            data = os.read(proc.stdout.fileno(), 65536)
                            if not data:
                                break
                            output.write(data)
                            output.flush()
                            try:
                                sys.stdout.buffer.write(data)
                                sys.stdout.buffer.flush()
                            except BrokenPipeError:
                                pass
                        status = proc.wait()
                    finally:
                        proc.stdout.close()
            except OSError as exc:
                print("Launch/log error: " + str(exc), file=sys.stderr)
                return 1
            elapsed = round(time.monotonic() - tick)
            status = status if status >= 0 else 128 - status
            writer.writerow([label, "paired" if r2 else "single", start,
                             timestamp(), elapsed, status])
            handle.flush()
            print("\nFinished: {}\nElapsed: {} seconds\nStatus: {}".format(
                label, elapsed, status), flush=True)
            if status:
                failed = True
                if not args.continue_on_error:
                    print("Stopping after failed sample. Timings:", batch / "timings.tsv")
                    return status
    print("Finished. Timings:", batch / "timings.tsv")
    return 1 if failed else 0

if __name__ == "__main__":
    sys.exit(main())
