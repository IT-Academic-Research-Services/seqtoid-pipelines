#!/usr/bin/env python3
"""
Compare Phase 1 (CZ ID WDL/Python) and Phase 2 (Rust) short-read mNGS outputs.

Typical layout
--------------
    validation-12-01-2026/
      phase1/
        ERR11417004/
      phase2/
        ERR11417004_20261201-140006-dev/

Run
---
    python3 validate_short_reads.py phase1 phase2 \
        --phase1-format wdl --phase2-format rust

Formats
-------
* wdl: full local MiniWDL/CZ ID run (call-host_filter, call-non_host_alignment,
  call-postprocess, call-experimental). This is the preferred Phase 1 source.
* web-export: files downloaded from SeqToID/CZ ID web UI. This is intentionally
  treated as a limited validation source because most raw pipeline checkpoints
  are not exported.
* rust: Phase 2 Rust pipeline sample output directory.
* production: the root-level output bundle exposed by the production SeqToID/CZ ID Results page.
* auto: inspect each sample directory and choose one of the above.

The script discovers immediate sample directories below each root.  A sample key is
the directory name before the first underscore, so for example:

    phase1/ERR11417004
    phase2/ERR11417004_20261201-140006-dev

are paired automatically.

Design principles
-----------------
* Compare pipeline artifacts, not web/UI export artifacts.
* Preserve raw SHA256 for provenance/exact identity, but do not require byte identity
  when a semantic comparison is more appropriate.
* Use the legacy validator tolerances: numeric absolute differences <=0.005 are
  equivalent, >0.005 to <=0.05 are warnings, and >0.05 are significant.
* For keyed membership/mismatch proportions: <5% is equivalent, 5-10% is a
  warning, and >=10% is significant.
* Treat record order as irrelevant for streamed/concurrent outputs where possible.
* Report the earliest non-identical, warning, and significant checkpoints.
* Never compare Phase 1 final reconstructed non-host FASTQs to Phase 2 root
  nonhost_R1.fastq/nonhost_R2.fastq.  Those files represent different stages.
* Phase 1 subsampled_1.fa/subsampled_2.fa ARE compared to Phase 2 root
  nonhost_R1.fastq/nonhost_R2.fastq by read ID + sequence.

The script is standard-library-only.  If samtools is installed, BAM/SAM alignment
checks are enabled; otherwise those checks are reported as SKIP.
"""

from __future__ import annotations

import argparse
import csv
import fnmatch
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Iterator, Optional, Sequence


PASS = "PASS"
WARN = "WARN"
FAIL = "FAIL"
SKIP = "SKIP"

IDENTICAL = "identical"
EQUIVALENT = "equivalent"
WARNING = "warning"
SIGNIFICANT = "significant"
MISSING = "missing"
SKIPPED = "skipped"

STATUS_RANK = {PASS: 0, SKIP: 0, WARN: 1, FAIL: 2}
STAGE_STATUS_RANK = {SKIP: -1, PASS: 0, WARN: 1, FAIL: 2}
CATEGORY_RANK = {IDENTICAL: 0, EQUIVALENT: 1, SKIPPED: 1, WARNING: 2, SIGNIFICANT: 3, MISSING: 3}
MOD128 = 1 << 128


def status_for_category(category: str) -> str:
    if category in (IDENTICAL, EQUIVALENT):
        return PASS
    if category == WARNING:
        return WARN
    if category in (SIGNIFICANT, MISSING):
        return FAIL
    return SKIP


def category_for_status(status: str, *, identical: bool = False) -> str:
    if identical:
        return IDENTICAL
    return {PASS: EQUIVALENT, WARN: WARNING, FAIL: SIGNIFICANT, SKIP: SKIPPED}.get(status, SIGNIFICANT)


def worse_category(a: str, b: str) -> str:
    return a if CATEGORY_RANK.get(a, 99) >= CATEGORY_RANK.get(b, 99) else b


@dataclass
class Result:
    sample: str
    stage_order: int
    stage: str
    check: str
    status: str
    phase1_path: str = ""
    phase2_path: str = ""
    details: str = ""
    metrics: dict[str, Any] = field(default_factory=dict)
    category: str = ""
    phase1_sha256: str = ""
    phase2_sha256: str = ""
    sha256_equal: Optional[bool] = None


@dataclass(frozen=True)
class ArtifactSpec:
    stage_order: int
    stage: str
    name: str
    phase1: tuple[str, ...]
    phase2: tuple[str, ...]
    kind: str
    required: bool = True
    nr_backend_sensitive: bool = False
    ignore_json_keys: tuple[str, ...] = ()


class SampleIndex:
    """Index all files under one sample directory once."""

    def __init__(self, root: Path):
        self.root = root
        self.files: list[Path] = []
        self.by_basename: dict[str, list[Path]] = {}
        for dirpath, _, filenames in os.walk(root):
            d = Path(dirpath)
            for name in filenames:
                p = d / name
                self.files.append(p)
                self.by_basename.setdefault(name, []).append(p)

    def locate(self, patterns: Sequence[str], sample: str) -> tuple[Optional[Path], str]:
        """
        Locate an artifact.  Patterns may be basenames, relative suffixes, or globs.
        Exact relative-suffix matches are preferred over basename matches.
        """
        all_hits: list[tuple[int, int, Path, str]] = []

        for pattern_order, raw in enumerate(patterns):
            pattern = raw.format(sample=sample)
            normalized = pattern.replace("\\", "/").lstrip("./")
            basename = Path(normalized).name
            has_glob = any(c in normalized for c in "*?[")

            candidates: Iterable[Path]
            if not has_glob and basename in self.by_basename:
                candidates = self.by_basename[basename]
            else:
                candidates = self.files

            for p in candidates:
                rel = p.relative_to(self.root).as_posix()
                base = p.name
                if has_glob:
                    matched = fnmatch.fnmatch(rel, normalized) or fnmatch.fnmatch(base, basename)
                else:
                    matched = rel == normalized or rel.endswith("/" + normalized) or base == basename
                if not matched:
                    continue

                if rel == normalized:
                    score = 0
                elif rel.endswith("/" + normalized):
                    score = 1
                elif base == basename:
                    score = 2
                else:
                    score = 3
                all_hits.append((pattern_order, score, p, rel))

        if not all_hits:
            return None, ""

        # De-duplicate paths while retaining best score.
        best_by_path: dict[Path, tuple[int, int, Path, str]] = {}
        for hit in all_hits:
            p = hit[2]
            if p not in best_by_path or hit[:2] < best_by_path[p][:2]:
                best_by_path[p] = hit

        hits = sorted(best_by_path.values(), key=lambda h: (h[0], h[1], len(h[3]), h[3]))
        chosen = hits[0][2]
        warning = ""
        equally_good = [h for h in hits if h[:2] == hits[0][:2]]
        if len(equally_good) > 1:
            warning = "multiple matches; selected shortest/best relative path"
        return chosen, warning

    def matching_files(self, pattern: str) -> dict[str, Path]:
        out: dict[str, Path] = {}
        for p in self.files:
            rel = p.relative_to(self.root).as_posix()
            if fnmatch.fnmatch(rel, pattern) or fnmatch.fnmatch(p.name, Path(pattern).name):
                out[p.name] = p
        return out


# ---------------------------------------------------------------------------
# Sample discovery / pairing
# ---------------------------------------------------------------------------


def sample_key(dirname: str) -> str:
    # Benchmark runners may prefix MiniWDL sample directories with an ordinal,
    # e.g. 001_SRR23038836. Strip that transport-only prefix before deriving
    # the biological sample key. Timestamp/suffix handling then remains the
    # same as for Phase 2 directories such as SRR23038836_20261201-140006-dev.
    dirname = re.sub(r"^\d+_", "", dirname)
    return dirname.split("_", 1)[0]


def discover_samples(root: Path) -> dict[str, list[Path]]:
    groups: dict[str, list[Path]] = {}
    if not root.is_dir():
        raise ValueError(f"Not a directory: {root}")
    for p in sorted(root.iterdir()):
        if p.is_dir() and not p.name.startswith("."):
            groups.setdefault(sample_key(p.name), []).append(p)
    return groups


def choose_sample_dir(key: str, dirs: list[Path]) -> tuple[Path, str]:
    exact = [p for p in dirs if p.name == key]
    if len(exact) == 1:
        return exact[0], ""
    if len(dirs) == 1:
        return dirs[0], ""
    # Timestamped Phase 2 directories sort chronologically if formatted YYYYMMDD-HHMMSS.
    chosen = sorted(dirs, key=lambda p: p.name)[-1]
    names = ", ".join(p.name for p in dirs)
    return chosen, f"multiple directories for {key}; selected {chosen.name} from [{names}]"


def pair_samples(root1: Path, root2: Path) -> tuple[list[tuple[str, Path, Path, list[str]]], list[str]]:
    g1 = discover_samples(root1)
    g2 = discover_samples(root2)
    keys = sorted(set(g1) | set(g2))
    pairs: list[tuple[str, Path, Path, list[str]]] = []
    errors: list[str] = []

    for key in keys:
        if key not in g1:
            errors.append(f"{key}: present only in {root2}")
            continue
        if key not in g2:
            errors.append(f"{key}: present only in {root1}")
            continue
        p1, w1 = choose_sample_dir(key, g1[key])
        p2, w2 = choose_sample_dir(key, g2[key])
        warnings = [w for w in (w1, w2) if w]
        pairs.append((key, p1, p2, warnings))
    return pairs, errors


# ---------------------------------------------------------------------------
# Layout format detection
# ---------------------------------------------------------------------------


KNOWN_FORMATS = ("auto", "wdl", "production", "web-export", "rust")


def _relative_paths(idx: SampleIndex) -> list[str]:
    return [p.relative_to(idx.root).as_posix() for p in idx.files]


def format_evidence(idx: SampleIndex, fmt: str) -> tuple[bool, str]:
    """Return whether a sample directory looks like the requested layout."""
    rels = _relative_paths(idx)
    basenames = set(idx.by_basename)

    if fmt == "wdl":
        expected = (
            "call-host_filter",
            "call-non_host_alignment",
            "call-postprocess",
            "call-experimental",
        )
        present_dirs: set[str] = set()
        for _, dirnames, _ in os.walk(idx.root):
            present_dirs.update(dirnames)
        found = [d for d in expected if d in present_dirs]
        return (len(found) >= 2,
                "MiniWDL call directories found: " + ", ".join(found) if found
                else "no MiniWDL call-* stage directories found")

    if fmt == "production":
        # This is the actual root-level result bundle exposed by the production
        # Phase 1 web Results page.  It is not the old metadata/BIOM-only export.
        distinctive = {
            "gsnap.blast.m8",
            "rapsearch2.blast.m8",
            "subsampled_1.fa",
            "nonhost_R1.fastq",
            "host_filter_output.json",
            "postprocess_output.json",
            "merged.m8",
        }
        hits = sorted(distinctive & basenames)
        ok = len(hits) >= 2
        return ok, (
            "production result-bundle evidence: " + ", ".join(hits)
            if hits else "no production root-result artifacts found"
        )

    if fmt == "web-export":
        web_named = any(
            name.endswith("_taxon_report.csv")
            or name.endswith("_contig_summary_report.csv")
            or name.endswith("_reads_per_transcript.kallisto.tsv")
            for name in basenames
        )
        metadata = "sample_metadata.csv" in basenames or "sample_overviews.csv" in basenames
        biom = "Combined Microbiome File.biom" in basenames
        ok = web_named and (metadata or biom)
        return ok, (
            f"legacy web-export evidence: prefixed_reports={web_named}, metadata={metadata}, biom={biom}"
        )

    if fmt == "rust":
        # Require root-style Phase 2 evidence, not merely filenames that also occur
        # somewhere inside a MiniWDL call directory.
        roots = set(r for r in rels if "/" not in r)
        root_hits = sorted({
            "fastqs.count", "gsnap.m8", "rapsearch2.m8", "refined.m8",
            "taxon_counts_with_dcr.json", "coverage_viz_summary.json",
        } & roots)
        assembly_hits = [
            r for r in rels
            if r in ("assembly/contigs.fasta", "assembly/refined_taxon_counts_with_dcr.json")
        ]
        ok = len(root_hits) >= 2 or (root_hits and assembly_hits)
        return ok, (
            "Rust root artifacts: " + ", ".join(root_hits + assembly_hits)
            if (root_hits or assembly_hits)
            else "no Phase 2 Rust root artifact pattern found"
        )

    if fmt == "auto":
        return True, "auto"

    return False, f"unknown format {fmt}"


def detect_format(idx: SampleIndex) -> tuple[str, str]:
    # Order matters because a WDL run contains many of the same basenames as Rust.
    for fmt in ("wdl", "production", "web-export", "rust"):
        ok, evidence = format_evidence(idx, fmt)
        if ok:
            return fmt, evidence
    return "unknown", "directory did not match wdl, production, web-export, or rust signatures"


def resolve_format(idx: SampleIndex, requested: str) -> tuple[str, bool, str]:
    if requested == "auto":
        detected, evidence = detect_format(idx)
        return detected, detected != "unknown", evidence
    ok, evidence = format_evidence(idx, requested)
    return requested, ok, evidence


# ---------------------------------------------------------------------------
# Generic IO and fingerprints
# ---------------------------------------------------------------------------


def is_gzip_file(path: Path) -> bool:
    """Detect gzip from magic bytes rather than trusting the filename suffix."""
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text(path: Path):
    # Phase 1 may emit plain FASTQ while Phase 2 emits .gz, and historical
    # runs can also contain a plain-text file with a .gz suffix.  Detect the
    # actual stream type so sequence comparisons are format-agnostic.
    if is_gzip_file(path):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "rt", encoding="utf-8", errors="replace", newline="")


def human_int(n: int) -> str:
    return f"{n:,}"


@dataclass(frozen=True)
class MultiFingerprint:
    count: int
    sum128: int
    sumsq128: int
    xor128: int

    def short(self) -> str:
        return f"n={self.count},sum={self.sum128:032x}"


def fingerprint_records(records: Iterable[bytes]) -> MultiFingerprint:
    count = 0
    total = 0
    total_sq = 0
    xor = 0
    for record in records:
        digest = hashlib.blake2b(record, digest_size=16).digest()
        value = int.from_bytes(digest, "big")
        count += 1
        total = (total + value) % MOD128
        total_sq = (total_sq + value * value) % MOD128
        xor ^= value
    return MultiFingerprint(count, total, total_sq, xor)


def iter_nonempty_lines(path: Path, skip_comments: bool = False) -> Iterator[bytes]:
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if skip_comments and line.startswith("#"):
                continue
            yield line.encode("utf-8")


def line_fingerprint(path: Path, skip_comments: bool = False) -> MultiFingerprint:
    return fingerprint_records(iter_nonempty_lines(path, skip_comments=skip_comments))


def normalize_read_id(header: str) -> str:
    h = header.strip()
    if h.startswith((">", "@")):
        h = h[1:]
    token = h.split()[0] if h.split() else h
    # Do not strip /1 or /2: mate identity is meaningful.
    return token


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    with open_text(path) as fh:
        header: Optional[str] = None
        seq_parts: list[str] = []
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield normalize_read_id(header), "".join(seq_parts).upper()
                header = line
                seq_parts = []
            else:
                if header is None:
                    raise ValueError(f"Malformed FASTA {path}: sequence before header")
                seq_parts.append(line)
        if header is not None:
            yield normalize_read_id(header), "".join(seq_parts).upper()


def iter_fastq(path: Path) -> Iterator[tuple[str, str, str]]:
    with open_text(path) as fh:
        record_no = 0
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline()
            plus = fh.readline()
            q = fh.readline()
            record_no += 1
            if not (s and plus and q):
                raise ValueError(f"Truncated FASTQ {path} at record {record_no}")
            if not h.startswith("@"):
                raise ValueError(f"Malformed FASTQ {path} at record {record_no}: header does not start @")
            if not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ {path} at record {record_no}: plus line missing")
            seq = s.strip().upper()
            qual = q.rstrip("\r\n")
            if len(seq) != len(qual):
                raise ValueError(f"Malformed FASTQ {path} at record {record_no}: sequence/quality length mismatch")
            yield normalize_read_id(h), seq, qual


def infer_sequence_format(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if name.endswith((".fa", ".fasta", ".fna", ".faa")):
        return "fasta"
    if name.endswith((".fq", ".fastq")):
        return "fastq"
    with open_text(path) as fh:
        first = fh.read(1)
    if first == ">":
        return "fasta"
    if first == "@":
        return "fastq"
    raise ValueError(f"Cannot infer FASTA/FASTQ format: {path}")


def iter_sequence_records(path: Path) -> Iterator[bytes]:
    fmt = infer_sequence_format(path)
    if fmt == "fasta":
        for rid, seq in iter_fasta(path):
            yield f"{rid}\t{seq}".encode()
    else:
        for rid, seq, _ in iter_fastq(path):
            yield f"{rid}\t{seq}".encode()


def sequence_fingerprint(paths: Sequence[Path]) -> MultiFingerprint:
    def records() -> Iterator[bytes]:
        for path in paths:
            yield from iter_sequence_records(path)
    return fingerprint_records(records())


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(8 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def read_count_value(path: Path) -> float:
    """Read a scalar, singleton JSON count, or explicit subsampled_out contract."""
    with open_text(path) as fh:
        text = fh.read().strip()
    try:
        value = json.loads(text)
    except json.JSONDecodeError:
        value = text
    if isinstance(value, dict):
        if path.name == "subsampled_out.count" and "subsampled_out" in value:
            # Phase 1 also includes a subsampled flag; it is not a count.
            value = value["subsampled_out"]
        else:
            if len(value) != 1:
                raise ValueError(f"Expected one count field in {path}, got {len(value)}")
            value = next(iter(value.values()))
    if isinstance(value, bool) or not isinstance(value, (str, int, float)):
        raise ValueError(f"Expected a numeric scalar count in {path}")
    try:
        count = float(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"Invalid numeric count in {path}: {value!r}") from exc
    if not math.isfinite(count) or count < 0 or not count.is_integer():
        raise ValueError(f"Expected a finite nonnegative integer count in {path}: {value!r}")
    return count


def numeric_category(diff: float, pass_atol: float, warn_atol: float) -> str:
    # Exact semantic equality is IDENTICAL even when the raw files differ
    # byte-for-byte.  Non-zero differences use the legacy tolerance bands.
    #   0          identical
    #   (0, 0.005] equivalent
    #   (0.005, .05] warning
    #   > .05       significant
    if diff == 0:
        return IDENTICAL
    if diff <= pass_atol:
        return EQUIVALENT
    if diff <= warn_atol:
        return WARNING
    return SIGNIFICANT


def float_status(diff: float, pass_atol: float, warn_atol: float) -> str:
    return status_for_category(numeric_category(diff, pass_atol, warn_atol))


def proportion_category(prop: float) -> str:
    # Preserve the legacy set/mismatch thresholds exactly:
    #   < 5% equivalent, 5-10% warning, >= 10% significant
    if prop < 0.05:
        return EQUIVALENT
    if prop < 0.10:
        return WARNING
    return SIGNIFICANT


def proportion_status(prop: float) -> str:
    return status_for_category(proportion_category(prop))


def discrepancy_proportion(only1: int, only2: int, common: int) -> float:
    union = only1 + only2 + common
    return (only1 + only2) / union if union else 0.0


def record_count_discrepancy(n1: int, n2: int) -> float:
    denom = max(n1, n2)
    return abs(n1 - n2) / denom if denom else 0.0


def attach_checksums(result: Result, p1: Optional[Path], p2: Optional[Path]) -> Result:
    if p1 is not None and p1.is_file():
        result.phase1_sha256 = file_sha256(p1)
    if p2 is not None and p2.is_file():
        result.phase2_sha256 = file_sha256(p2)
    if result.phase1_sha256 and result.phase2_sha256:
        result.sha256_equal = result.phase1_sha256 == result.phase2_sha256
        if result.sha256_equal:
            result.category = IDENTICAL
            result.status = PASS
        elif not result.category:
            result.category = category_for_status(result.status)
    elif not result.category:
        result.category = MISSING if result.status == FAIL else SKIPPED
    return result


def checksum_detail(result: Result) -> str:
    if result.sha256_equal is True:
        return f"sha256=identical ({result.phase1_sha256})"
    if result.phase1_sha256 and result.phase2_sha256:
        return (
            "sha256=different "
            f"p1={result.phase1_sha256[:16]}... p2={result.phase2_sha256[:16]}..."
        )
    return ""


def checksum_manifest(paths: Sequence[Path]) -> str:
    return ";".join(f"{p.name}={file_sha256(p)}" for p in paths)


# ---------------------------------------------------------------------------
# JSON semantic comparison
# ---------------------------------------------------------------------------


def strip_ignored_json_keys(obj: Any, ignored: set[str]) -> Any:
    if isinstance(obj, dict):
        return {
            k: strip_ignored_json_keys(v, ignored)
            for k, v in obj.items()
            if k not in ignored
        }
    if isinstance(obj, list):
        return [strip_ignored_json_keys(v, ignored) for v in obj]
    return obj


def json_sort_key(item: Any) -> str:
    return json.dumps(item, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def normalize_json(obj: Any) -> Any:
    """Normalize dictionaries and obviously set-like lists of dictionaries."""
    if isinstance(obj, dict):
        return {k: normalize_json(obj[k]) for k in sorted(obj)}
    if isinstance(obj, list):
        normalized = [normalize_json(v) for v in obj]
        if normalized and all(isinstance(v, dict) for v in normalized):
            candidate_keys = (
                "tax_id", "taxid", "tax_level", "accession_id", "accession",
                "contig_name", "read_id", "target_id", "id", "name",
            )
            for key in candidate_keys:
                if all(key in v for v in normalized):
                    vals = [str(v[key]) for v in normalized]
                    if len(set(vals)) == len(vals):
                        return sorted(normalized, key=lambda v: (str(v[key]), json_sort_key(v)))
        return normalized
    return obj


def unique_list_key(values: Sequence[Any]) -> Optional[tuple[str, ...]]:
    if not values or not all(isinstance(v, dict) for v in values):
        return None
    candidate_keys: tuple[tuple[str, ...], ...] = (
        ("tax_id",), ("taxid",), ("contig_name",), ("read_id",),
        ("target_id",), ("accession_id",), ("accession",), ("id",), ("name",),
        ("tax_id", "tax_level"), ("taxid", "tax_level"),
        ("accession_id", "tax_level"), ("accession", "tax_level"),
    )
    for keys in candidate_keys:
        if all(all(key in v for key in keys) for v in values):
            vals = [tuple(str(v[key]) for key in keys) for v in values]
            if len(set(vals)) == len(vals):
                return keys
    return None


def list_key_value(item: dict[str, Any], keys: tuple[str, ...]) -> tuple[str, ...]:
    return tuple(str(item[key]) for key in keys)


def list_key_label(keys: tuple[str, ...]) -> str:
    return "+".join(keys)


def _new_json_stats() -> dict[str, Any]:
    return {
        "numeric_compared": 0,
        "numeric_equivalent": 0,
        "numeric_warning": 0,
        "numeric_significant": 0,
        "max_abs_diff": 0.0,
        "max_membership_discrepancy": 0.0,
        "membership_checks": 0,
        "only_phase1": 0,
        "only_phase2": 0,
        "common_keys": 0,
        "text_compared": 0,
        "text_mismatches": 0,
        "structural_mismatches": 0,
        "mismatches": [],
        "category": EQUIVALENT,
    }


def _bump_json_category(stats: dict[str, Any], category: str) -> None:
    stats["category"] = worse_category(stats.get("category", EQUIVALENT), category)


def compare_json_values(a: Any, b: Any, pass_atol: float, warn_atol: float, path: str = "$",
                        stats: Optional[dict[str, Any]] = None) -> tuple[str, dict[str, Any]]:
    if stats is None:
        stats = _new_json_stats()

    if isinstance(a, bool) or isinstance(b, bool):
        stats["text_compared"] += 1
        if a != b:
            stats["text_mismatches"] += 1
            if len(stats["mismatches"]) < 20:
                stats["mismatches"].append(f"{path}: {a!r} != {b!r}")
        return status_for_category(stats["category"]), stats

    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        af = float(a)
        bf = float(b)
        stats["numeric_compared"] += 1
        if math.isnan(af) and math.isnan(bf):
            stats["numeric_equivalent"] += 1
            return status_for_category(stats["category"]), stats
        if math.isinf(af) or math.isinf(bf):
            cat = EQUIVALENT if af == bf else SIGNIFICANT
            stats[f"numeric_{cat}"] = stats.get(f"numeric_{cat}", 0) + 1
            if af != bf and len(stats["mismatches"]) < 20:
                stats["mismatches"].append(f"{path}: {af} != {bf}")
            _bump_json_category(stats, cat)
            return status_for_category(stats["category"]), stats
        diff = abs(af - bf)
        stats["max_abs_diff"] = max(stats["max_abs_diff"], diff)
        cat = numeric_category(diff, pass_atol, warn_atol)
        stats[f"numeric_{cat}"] = stats.get(f"numeric_{cat}", 0) + 1
        if cat == SIGNIFICANT and len(stats["mismatches"]) < 20:
            stats["mismatches"].append(f"{path}: {af} != {bf} (diff={diff:g})")
        _bump_json_category(stats, cat)
        return status_for_category(stats["category"]), stats

    if type(a) is not type(b):
        stats["structural_mismatches"] += 1
        if len(stats["mismatches"]) < 20:
            stats["mismatches"].append(f"{path}: type {type(a).__name__} != {type(b).__name__}")
        _bump_json_category(stats, SIGNIFICANT)
        return status_for_category(stats["category"]), stats

    if isinstance(a, dict):
        ka, kb = set(a), set(b)
        only1, only2, common = ka - kb, kb - ka, ka & kb
        if only1 or only2:
            prop = discrepancy_proportion(len(only1), len(only2), len(common))
            cat = proportion_category(prop)
            stats["membership_checks"] += 1
            stats["max_membership_discrepancy"] = max(stats["max_membership_discrepancy"], prop)
            stats["only_phase1"] += len(only1)
            stats["only_phase2"] += len(only2)
            stats["common_keys"] += len(common)
            if len(stats["mismatches"]) < 20:
                stats["mismatches"].append(
                    f"{path}: key discrepancy={prop:.6f} "
                    f"only_phase1={len(only1)} only_phase2={len(only2)} common={len(common)}"
                )
            _bump_json_category(stats, cat)
        for key in sorted(common):
            compare_json_values(a[key], b[key], pass_atol, warn_atol, f"{path}.{key}", stats)
        return status_for_category(stats["category"]), stats

    if isinstance(a, list):
        key_a = unique_list_key(a)
        key_b = unique_list_key(b)
        if key_a and key_a == key_b:
            key_label = list_key_label(key_a)
            m1 = {list_key_value(v, key_a): v for v in a}
            m2 = {list_key_value(v, key_a): v for v in b}
            k1, k2 = set(m1), set(m2)
            only1, only2, common = k1 - k2, k2 - k1, k1 & k2
            prop = discrepancy_proportion(len(only1), len(only2), len(common))
            stats["membership_checks"] += 1
            stats["max_membership_discrepancy"] = max(stats["max_membership_discrepancy"], prop)
            stats["only_phase1"] += len(only1)
            stats["only_phase2"] += len(only2)
            stats["common_keys"] += len(common)
            _bump_json_category(stats, proportion_category(prop))
            if only1 or only2:
                if len(stats["mismatches"]) < 20:
                    stats["mismatches"].append(
                        f"{path}: {key_label} discrepancy={prop:.6f} "
                        f"only_phase1={len(only1)} only_phase2={len(only2)} common={len(common)}"
                    )
            for key in sorted(common):
                key_text = "|".join(key)
                compare_json_values(m1[key], m2[key], pass_atol, warn_atol,
                                    f"{path}[{key_label}={key_text}]", stats)
            return status_for_category(stats["category"]), stats

        if len(a) != len(b):
            stats["structural_mismatches"] += 1
            if len(stats["mismatches"]) < 20:
                stats["mismatches"].append(f"{path}: list length {len(a)} != {len(b)}")
            _bump_json_category(stats, SIGNIFICANT)
            return status_for_category(stats["category"]), stats
        for i, (av, bv) in enumerate(zip(a, b)):
            compare_json_values(av, bv, pass_atol, warn_atol, f"{path}[{i}]", stats)
        return status_for_category(stats["category"]), stats

    stats["text_compared"] += 1
    if a != b:
        stats["text_mismatches"] += 1
        if len(stats["mismatches"]) < 20:
            stats["mismatches"].append(f"{path}: {a!r} != {b!r}")
    return status_for_category(stats["category"]), stats


def compare_json_files(p1: Path, p2: Path, pass_atol: float, warn_atol: float,
                       ignore_keys: Sequence[str] = ()) -> tuple[str, str, dict[str, Any]]:
    with open_text(p1) as fh:
        a = json.load(fh)
    with open_text(p2) as fh:
        b = json.load(fh)
    ignored = set(ignore_keys)
    a = normalize_json(strip_ignored_json_keys(a, ignored))
    b = normalize_json(strip_ignored_json_keys(b, ignored))
    _status, stats = compare_json_values(a, b, pass_atol, warn_atol)
    text_prop = (
        stats["text_mismatches"] / stats["text_compared"]
        if stats["text_compared"] else 0.0
    )
    if stats["text_mismatches"]:
        _bump_json_category(stats, proportion_category(text_prop))
    if (stats["category"] == EQUIVALENT and stats["max_abs_diff"] == 0.0 and
            stats["max_membership_discrepancy"] == 0.0 and
            stats["text_mismatches"] == 0 and stats["structural_mismatches"] == 0):
        stats["category"] = IDENTICAL
    status = status_for_category(stats["category"])
    stats["text_mismatch_proportion"] = text_prop
    details = (
        f"category={stats['category']}, numeric={stats['numeric_compared']}, "
        f"numeric_equivalent={stats['numeric_equivalent']}, "
        f"numeric_warning={stats['numeric_warning']}, "
        f"numeric_significant={stats['numeric_significant']}, "
        f"max_abs_diff={stats['max_abs_diff']:g}, "
        f"max_membership_discrepancy={stats['max_membership_discrepancy']:.6f}, "
        f"text_mismatches={stats['text_mismatches']}/{stats['text_compared']} ({text_prop:.6f})"
    )
    if stats["mismatches"]:
        details += "; " + " | ".join(stats["mismatches"][:5])
    return status, details, stats


# ---------------------------------------------------------------------------
# Delimited tables / Kallisto
# ---------------------------------------------------------------------------


def sniff_delimiter(path: Path) -> str:
    with open_text(path) as fh:
        sample = fh.read(8192)
    try:
        return csv.Sniffer().sniff(sample, delimiters="\t,").delimiter
    except csv.Error:
        return "\t" if "\t" in sample else ","


def parse_float(value: str) -> Optional[float]:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def compare_tables(p1: Path, p2: Path, pass_atol: float, warn_atol: float,
                   preferred_keys: Sequence[str] = (),
                   fieldnames: Optional[Sequence[str]] = None) -> tuple[str, str, dict[str, Any]]:
    d1 = sniff_delimiter(p1)
    d2 = sniff_delimiter(p2)
    with open_text(p1) as f1, open_text(p2) as f2:
        r1 = csv.DictReader(f1, delimiter=d1, fieldnames=fieldnames)
        r2 = csv.DictReader(f2, delimiter=d2, fieldnames=fieldnames)
        rows1 = list(r1)
        rows2 = list(r2)
        fields1 = r1.fieldnames or []
        fields2 = r2.fieldnames or []

    if fieldnames is not None:
        # Explicit headerless contract: reject malformed rows and duplicate IDs.
        for path, rows in ((p1, rows1), (p2, rows2)):
            seen = set()
            for number, row in enumerate(rows, 1):
                if None in row or any(row.get(f) is None for f in fieldnames):
                    raise ValueError(f"Malformed headerless table {path}, row {number}")
                target = row[fieldnames[0]]
                if not re.fullmatch(r"ERCC-\d{5}", target):
                    raise ValueError(f"Invalid ERCC target in {path}, row {number}: {target!r}")
                if target in seen:
                    raise ValueError(f"Duplicate ERCC target in {path}: {target}")
                seen.add(target)
                value = row[fieldnames[1]]
                if not re.fullmatch(r"\d+", value):
                    raise ValueError(f"Invalid ERCC count in {path}, row {number}: {value!r}")

    common_fields = [f for f in fields1 if f in fields2]
    if not common_fields:
        fp1 = line_fingerprint(p1)
        fp2 = line_fingerprint(p2)
        equal = fp1 == fp2
        prop = record_count_discrepancy(fp1.count, fp2.count)
        count_category = proportion_category(prop)
        status = PASS if equal else FAIL
        return status, (
            f"category={IDENTICAL if equal else SIGNIFICANT}; "
            f"line multiset phase1={fp1.short()} phase2={fp2.short()}, "
            f"record_count_discrepancy={prop:.6f} ({count_category})"
        ), {
            "phase1_rows": fp1.count,
            "phase2_rows": fp2.count,
            "record_count_discrepancy": prop,
            "category": IDENTICAL if equal else SIGNIFICANT,
        }

    key = next((k for k in preferred_keys if k in common_fields), None)
    if key is None:
        key = next((k for k in (
            "target_id", "contig_name", "tax_id", "accession_id", "accession", "id", "name"
        ) if k in common_fields), None)
    if key is None:
        key = common_fields[0]

    vals1 = [row.get(key, "") for row in rows1]
    vals2 = [row.get(key, "") for row in rows2]
    if len(set(vals1)) != len(vals1) or len(set(vals2)) != len(vals2):
        fp1 = line_fingerprint(p1)
        fp2 = line_fingerprint(p2)
        equal = fp1 == fp2
        prop = record_count_discrepancy(fp1.count, fp2.count)
        count_category = proportion_category(prop)
        status = PASS if equal else FAIL
        return status, (
            f"category={IDENTICAL if equal else SIGNIFICANT}; duplicate table keys; "
            f"line multiset phase1={fp1.short()} phase2={fp2.short()}, "
            f"record_count_discrepancy={prop:.6f} ({count_category})"
        ), {
            "phase1_rows": fp1.count,
            "phase2_rows": fp2.count,
            "record_count_discrepancy": prop,
            "category": IDENTICAL if equal else SIGNIFICANT,
        }

    m1 = {row.get(key, ""): row for row in rows1}
    m2 = {row.get(key, ""): row for row in rows2}
    k1, k2 = set(m1), set(m2)
    common = k1 & k2
    only1, only2 = k1 - k2, k2 - k1
    id_prop = discrepancy_proportion(len(only1), len(only2), len(common))
    category = proportion_category(id_prop)

    f1set, f2set = set(fields1), set(fields2)
    fcommon = f1set & f2set
    field_prop = discrepancy_proportion(len(f1set-f2set), len(f2set-f1set), len(fcommon))
    if f1set != f2set:
        category = worse_category(category, proportion_category(field_prop))

    numeric_identical = 0
    numeric_equivalent = 0
    numeric_warning = 0
    numeric_significant = 0
    max_diff = 0.0
    text_compared = 0
    text_mismatches = 0

    compare_fields = [f for f in common_fields if f != key]
    for rid in common:
        a = m1[rid]
        b = m2[rid]
        for col in compare_fields:
            av = (a.get(col) or "").strip()
            bv = (b.get(col) or "").strip()
            af = parse_float(av)
            bf = parse_float(bv)
            if af is not None and bf is not None:
                diff = abs(af - bf)
                max_diff = max(max_diff, diff)
                cat = numeric_category(diff, pass_atol, warn_atol)
                if cat == IDENTICAL:
                    numeric_identical += 1
                elif cat == EQUIVALENT:
                    numeric_equivalent += 1
                elif cat == WARNING:
                    numeric_warning += 1
                else:
                    numeric_significant += 1
                category = worse_category(category, cat)
            else:
                text_compared += 1
                if av != bv:
                    text_mismatches += 1

    text_prop = text_mismatches / text_compared if text_compared else 0.0
    if text_mismatches:
        category = worse_category(category, proportion_category(text_prop))

    if (id_prop == 0.0 and field_prop == 0.0 and numeric_warning == 0 and
            numeric_significant == 0 and text_mismatches == 0 and max_diff == 0.0):
        category = IDENTICAL
    status = status_for_category(category)
    details = (
        f"category={category}, key={key}, rows={len(rows1)}/{len(rows2)}, "
        f"common={len(common)}, only_phase1={len(only1)}, only_phase2={len(only2)}, "
        f"id_discrepancy={id_prop:.6f}, field_discrepancy={field_prop:.6f}, "
        f"numeric_identical={numeric_identical}, numeric_equivalent={numeric_equivalent}, numeric_warning={numeric_warning}, "
        f"numeric_significant={numeric_significant}, max_abs_diff={max_diff:g}, "
        f"text_mismatches={text_mismatches}/{text_compared} ({text_prop:.6f})"
    )
    metrics = {
        "key": key,
        "phase1_rows": len(rows1),
        "phase2_rows": len(rows2),
        "common_keys": len(common),
        "only_phase1": len(only1),
        "only_phase2": len(only2),
        "id_discrepancy_proportion": id_prop,
        "field_discrepancy_proportion": field_prop,
        "numeric_identical_cells": numeric_identical,
        "numeric_compared_cells": numeric_identical + numeric_equivalent + numeric_warning + numeric_significant,
        "numeric_equivalent_cells": numeric_equivalent,
        "numeric_warning_cells": numeric_warning,
        "numeric_significant_cells": numeric_significant,
        "text_compared_cells": text_compared,
        "text_mismatches": text_mismatches,
        "text_mismatch_proportion": text_prop,
        "max_abs_diff": max_diff,
        "category": category,
    }
    return status, details, metrics


# ---------------------------------------------------------------------------
# SAM/BAM normalized comparison (optional samtools dependency)
# ---------------------------------------------------------------------------


def sam_records(path: Path) -> Iterator[bytes]:
    samtools = shutil.which("samtools")
    if path.suffix.lower() == ".bam":
        if not samtools:
            raise RuntimeError("samtools not installed")
        cmd = [samtools, "view", str(path)]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        assert proc.stdout is not None
        try:
            for line in proc.stdout:
                # Ignore optional tags because sorting/tool implementations may add
                # non-biological metadata tags.  Compare core SAM columns 1..11.
                fields = line.rstrip("\n").split("\t")
                yield "\t".join(fields[:11]).encode()
        finally:
            stderr = proc.stderr.read() if proc.stderr else ""
            code = proc.wait()
            if code != 0:
                raise RuntimeError(f"samtools view failed for {path}: {stderr.strip()}")
    else:
        with open_text(path) as fh:
            for line in fh:
                if line.startswith("@") or not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                yield "\t".join(fields[:11]).encode()


def compare_alignment_files(p1: Path, p2: Path) -> tuple[str, str, dict[str, Any]]:
    if (p1.suffix.lower() == ".bam" or p2.suffix.lower() == ".bam") and not shutil.which("samtools"):
        return SKIP, "samtools not installed; SAM/BAM semantic check skipped", {"category": SKIPPED}
    fp1 = fingerprint_records(sam_records(p1))
    fp2 = fingerprint_records(sam_records(p2))
    equal = fp1 == fp2
    prop = record_count_discrepancy(fp1.count, fp2.count)
    count_category = proportion_category(prop)
    category = EQUIVALENT if equal else SIGNIFICANT
    status = status_for_category(category)
    return status, (
        f"category={category}, alignments phase1={fp1.short()} phase2={fp2.short()}, "
        f"record_count_discrepancy={prop:.6f} ({count_category})"
    ), {
        "phase1_records": fp1.count,
        "phase2_records": fp2.count,
        "record_count_discrepancy": prop,
        "record_count_category": count_category,
        "category": category,
    }


# ---------------------------------------------------------------------------
# Artifact contract
# ---------------------------------------------------------------------------


SPECS: tuple[ArtifactSpec, ...] = (
    # Input / QC
    ArtifactSpec(10, "INPUT_QC", "raw read count", ("fastqs.count",), ("fastqs.count",), "count"),
    ArtifactSpec(10, "INPUT_QC", "validation summary", ("validate_input_summary.json",), ("validate_input_summary.json",), "json"),
    ArtifactSpec(10, "INPUT_QC", "validated read count", ("validate_input_out.count",), ("validate_input_out.count",), "count"),

    # ERCC / fastp
    ArtifactSpec(20, "ERCC_FASTP", "ERCC Bowtie2 counts", ("bowtie2_ERCC_counts.tsv",), ("bowtie2_ERCC_counts.tsv",), "ercc_counts"),
    ArtifactSpec(20, "ERCC_FASTP", "ERCC filtered read count", ("bowtie2_ercc_filtered_out.count",), ("bowtie2_ercc_filtered_out.count",), "count"),
    ArtifactSpec(20, "ERCC_FASTP", "fastp metrics", ("fastp.json",), ("fastp.json",), "json", ignore_json_keys=("command", "version")),
    ArtifactSpec(20, "ERCC_FASTP", "fastp output read count", ("fastp_out.count",), ("fastp_out.count",), "count"),

    # Host filtering
    ArtifactSpec(30, "HOST_FILTER", "Bowtie2 host filtered count", ("bowtie2_host_filtered_out.count",), ("bowtie2_host_filtered_out.count",), "count"),
    ArtifactSpec(30, "HOST_FILTER", "HISAT2 host filtered count", ("hisat2_host_filtered_out.count",), ("hisat2_host_filtered_out.count",), "count"),
    ArtifactSpec(30, "HOST_FILTER", "host alignment", ("bowtie2_host.bam", "*bowtie2_host*.bam"), ("host_bt2_aligned_sorted.bam",), "alignment", required=False),

    # Kallisto
    ArtifactSpec(40, "KALLISTO", "Kallisto transcript abundance", ("reads_per_transcript.kallisto.tsv",), ("reads_per_transcript.kallisto.tsv",), "kallisto"),
    ArtifactSpec(40, "KALLISTO", "ERCC transcript counts", ("ERCC_counts.tsv",), ("ERCC_counts.tsv",), "table"),
    ArtifactSpec(40, "KALLISTO", "transcript-to-gene mapping", ("transcript_to_gene_mapping.kallisto.tsv",), ("transcript_to_gene_mapping.kallisto.tsv",), "unordered_lines"),

    # Dedup / subsample
    ArtifactSpec(50, "DEDUP_SUBSAMPLE", "duplicate clusters", ("clusters.csv",), ("clusters.csv",), "unordered_lines"),
    ArtifactSpec(50, "DEDUP_SUBSAMPLE", "duplicate cluster sizes", ("duplicate_cluster_sizes.tsv",), ("duplicate_cluster_sizes.tsv",), "unordered_lines"),
    ArtifactSpec(50, "DEDUP_SUBSAMPLE", "deduplicated read count", ("czid_dedup_out.count",), ("czid_dedup_out.count",), "count"),
    ArtifactSpec(50, "DEDUP_SUBSAMPLE", "subsampled read count", ("subsampled_out.count",), ("subsampled_out.count",), "count"),

    # Initial NT
    ArtifactSpec(60, "INITIAL_NT", "NT raw m8", ("gsnap.m8",), ("gsnap.m8",), "m8"),
    ArtifactSpec(60, "INITIAL_NT", "NT deduped m8", ("gsnap.deduped.m8",), ("gsnap.deduped.m8",), "m8"),
    ArtifactSpec(60, "INITIAL_NT", "NT hit summary", ("gsnap.hitsummary.tab",), ("gsnap.hitsummary.tab",), "hitsummary"),
    ArtifactSpec(60, "INITIAL_NT", "NT counts", ("gsnap_counts_with_dcr.json",), ("gsnap_counts_with_dcr.json",), "json"),

    # Initial NR
    ArtifactSpec(70, "INITIAL_NR", "NR raw m8", ("rapsearch2.m8",), ("rapsearch2.m8",), "m8", nr_backend_sensitive=True),
    ArtifactSpec(70, "INITIAL_NR", "NR deduped m8", ("rapsearch2.deduped.m8",), ("rapsearch2.deduped.m8",), "m8", nr_backend_sensitive=True),
    ArtifactSpec(70, "INITIAL_NR", "NR hit summary", ("rapsearch2.hitsummary.tab",), ("rapsearch2.hitsummary.tab",), "hitsummary", nr_backend_sensitive=True),
    ArtifactSpec(70, "INITIAL_NR", "NR counts", ("rapsearch2_counts_with_dcr.json",), ("rapsearch2_counts_with_dcr.json",), "json"),

    # Initial combined taxonomy / annotation
    ArtifactSpec(80, "INITIAL_TAXONOMY", "combined initial taxon counts", ("taxon_counts_with_dcr.json",), ("taxon_counts_with_dcr.json",), "json"),
    ArtifactSpec(80, "INITIAL_TAXONOMY", "annotated merged reads", ("annotated_merged.fa",), ("annotated_merged.fa",), "sequence"),
    ArtifactSpec(80, "INITIAL_TAXONOMY", "unidentified reads", ("unidentified.fa",), ("unidentified.fa",), "sequence"),

    # Initial taxid locator
    ArtifactSpec(90, "INITIAL_TAXID", "taxid annotated FASTA", ("taxid_annot.fasta",), ("taxid_annot.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid sorted NT", ("taxid_annot_sorted_nt.fasta",), ("taxid_annot_sorted_nt.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid sorted NR", ("taxid_annot_sorted_nr.fasta",), ("taxid_annot_sorted_nr.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid sorted genus NT", ("taxid_annot_sorted_genus_nt.fasta",), ("taxid_annot_sorted_genus_nt.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid sorted genus NR", ("taxid_annot_sorted_genus_nr.fasta",), ("taxid_annot_sorted_genus_nr.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid sorted family NT", ("taxid_annot_sorted_family_nt.fasta",), ("taxid_annot_sorted_family_nt.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid sorted family NR", ("taxid_annot_sorted_family_nr.fasta",), ("taxid_annot_sorted_family_nr.fasta",), "sequence"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations NT", ("taxid_locations_nt.json",), ("taxid_locations_nt.json",), "json"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations NR", ("taxid_locations_nr.json",), ("taxid_locations_nr.json",), "json"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations genus NT", ("taxid_locations_genus_nt.json",), ("taxid_locations_genus_nt.json",), "json"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations genus NR", ("taxid_locations_genus_nr.json",), ("taxid_locations_genus_nr.json",), "json"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations family NT", ("taxid_locations_family_nt.json",), ("taxid_locations_family_nt.json",), "json"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations family NR", ("taxid_locations_family_nr.json",), ("taxid_locations_family_nr.json",), "json"),
    ArtifactSpec(90, "INITIAL_TAXID", "taxid locations combined", ("taxid_locations_combined.json",), ("taxid_locations_combined.json",), "json"),

    # Assembly
    ArtifactSpec(100, "ASSEMBLY", "contigs", ("assembly/contigs.fasta", "contigs.fasta"), ("assembly/contigs.fasta",), "sequence"),
    ArtifactSpec(100, "ASSEMBLY", "all contigs", ("assembly/contigs_all.fasta", "contigs_all.fasta"), ("assembly/contigs_all.fasta",), "sequence"),
    ArtifactSpec(100, "ASSEMBLY", "scaffolds", ("assembly/scaffolds.fasta", "scaffolds.fasta"), ("assembly/scaffolds.fasta",), "sequence"),
    ArtifactSpec(100, "ASSEMBLY", "read-to-contig alignment", ("assembly/read-contig.sam", "read-contig.sam"), ("assembly/read-contig.bam",), "alignment", required=False),
    ArtifactSpec(100, "ASSEMBLY", "contig stats", ("assembly/contig_stats.json", "contig_stats.json"), ("assembly/contig_stats.json",), "json"),
    ArtifactSpec(100, "ASSEMBLY", "contig coverage", ("assembly/contig_coverage.json", "contig_coverage.json"), ("assembly/contig_coverage.json",), "json"),
    ArtifactSpec(100, "ASSEMBLY", "contig coverage summary", ("assembly/contig_coverage_summary.csv", "contig_coverage_summary.csv"), ("assembly/contig_coverage_summary.csv",), "table"),

    # Refined NT
    ArtifactSpec(110, "REFINED_NT", "NT contig blast m8", ("assembly/gsnap.blast.m8", "gsnap.blast.m8"), ("assembly/gsnap.blast.m8",), "m8"),
    ArtifactSpec(110, "REFINED_NT", "NT contig top m8", ("assembly/gsnap.blast.top.m8", "gsnap.blast.top.m8"), ("assembly/gsnap.blast.top.m8",), "m8"),
    ArtifactSpec(110, "REFINED_NT", "NT reassigned m8", ("assembly/gsnap.reassigned.m8", "gsnap.reassigned.m8"), ("assembly/gsnap.reassigned.m8",), "m8"),
    ArtifactSpec(110, "REFINED_NT", "NT refined hit summary", ("assembly/gsnap.hitsummary2.tab", "gsnap.hitsummary2.tab"), ("assembly/gsnap.hitsummary2.tab",), "hitsummary"),
    ArtifactSpec(110, "REFINED_NT", "NT refined counts", ("assembly/refined_gsnap_counts_with_dcr.json", "refined_gsnap_counts_with_dcr.json"), ("assembly/refined_gsnap_counts_with_dcr.json",), "json"),
    ArtifactSpec(110, "REFINED_NT", "NT contig summary", ("assembly/gsnap_contig_summary.json", "gsnap_contig_summary.json"), ("assembly/gsnap_contig_summary.json",), "json"),

    # Refined NR
    ArtifactSpec(120, "REFINED_NR", "NR contig blast m8", ("assembly/rapsearch2.blast.m8", "rapsearch2.blast.m8"), ("assembly/rapsearch2.blast.m8",), "m8", nr_backend_sensitive=True),
    ArtifactSpec(120, "REFINED_NR", "NR contig top m8", ("assembly/rapsearch2.blast.top.m8", "rapsearch2.blast.top.m8"), ("assembly/rapsearch2.blast.top.m8",), "m8", nr_backend_sensitive=True),
    ArtifactSpec(120, "REFINED_NR", "NR reassigned m8", ("assembly/rapsearch2.reassigned.m8", "rapsearch2.reassigned.m8"), ("assembly/rapsearch2.reassigned.m8",), "m8", nr_backend_sensitive=True),
    ArtifactSpec(120, "REFINED_NR", "NR refined hit summary", ("assembly/rapsearch2.hitsummary2.tab", "rapsearch2.hitsummary2.tab"), ("assembly/rapsearch2.hitsummary2.tab",), "hitsummary", nr_backend_sensitive=True),
    ArtifactSpec(120, "REFINED_NR", "NR refined counts", ("assembly/refined_rapsearch2_counts_with_dcr.json", "refined_rapsearch2_counts_with_dcr.json"), ("assembly/refined_rapsearch2_counts_with_dcr.json",), "json"),
    ArtifactSpec(120, "REFINED_NR", "NR contig summary", ("assembly/rapsearch2_contig_summary.json", "rapsearch2_contig_summary.json"), ("assembly/rapsearch2_contig_summary.json",), "json"),

    # Merged/refined final taxonomy
    ArtifactSpec(130, "MERGED_TAXONOMY", "merged refined m8", ("merged.m8",), ("refined.m8",), "m8", required=False),
    ArtifactSpec(130, "MERGED_TAXONOMY", "merged refined hit summary", ("merged.hitsummary2.tab",), ("refined.hitsummary.tab",), "hitsummary", required=False),
    ArtifactSpec(130, "MERGED_TAXONOMY", "merged taxon counts", ("merged_taxon_counts_with_dcr.json",), ("merged_taxon_counts_with_dcr.json",), "json"),
    ArtifactSpec(130, "MERGED_TAXONOMY", "combined contig summary", ("assembly/combined_contig_summary.json", "combined_contig_summary.json"), ("assembly/combined_contig_summary.json",), "json"),
    ArtifactSpec(130, "MERGED_TAXONOMY", "final refined taxon counts", ("assembly/refined_taxon_counts_with_dcr.json", "refined_taxon_counts_with_dcr.json"), ("assembly/refined_taxon_counts_with_dcr.json",), "json"),

    # Refined annotation / locator
    ArtifactSpec(140, "REFINED_TAXID", "refined annotated merged", ("assembly/refined_annotated_merged.fa", "refined_annotated_merged.fa"), ("assembly/refined_annotated_merged.fa",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined unidentified", ("assembly/refined_unidentified.fa", "refined_unidentified.fa"), ("assembly/refined_unidentified.fa",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "unique refined unidentified", ("assembly/unique_refined_unidentified.fa", "unique_refined_unidentified.fa"), ("assembly/unique_refined_unidentified.fa",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid annotated", ("assembly/refined_taxid_annot.fasta", "refined_taxid_annot.fasta"), ("assembly/refined_taxid_annot.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid sorted NT", ("assembly/refined_taxid_annot_sorted_nt.fasta", "refined_taxid_annot_sorted_nt.fasta"), ("assembly/refined_taxid_annot_sorted_nt.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid sorted NR", ("assembly/refined_taxid_annot_sorted_nr.fasta", "refined_taxid_annot_sorted_nr.fasta"), ("assembly/refined_taxid_annot_sorted_nr.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid sorted genus NT", ("assembly/refined_taxid_annot_sorted_genus_nt.fasta", "refined_taxid_annot_sorted_genus_nt.fasta"), ("assembly/refined_taxid_annot_sorted_genus_nt.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid sorted genus NR", ("assembly/refined_taxid_annot_sorted_genus_nr.fasta", "refined_taxid_annot_sorted_genus_nr.fasta"), ("assembly/refined_taxid_annot_sorted_genus_nr.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid sorted family NT", ("assembly/refined_taxid_annot_sorted_family_nt.fasta", "refined_taxid_annot_sorted_family_nt.fasta"), ("assembly/refined_taxid_annot_sorted_family_nt.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid sorted family NR", ("assembly/refined_taxid_annot_sorted_family_nr.fasta", "refined_taxid_annot_sorted_family_nr.fasta"), ("assembly/refined_taxid_annot_sorted_family_nr.fasta",), "sequence"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations NT", ("assembly/refined_taxid_locations_nt.json", "refined_taxid_locations_nt.json"), ("assembly/refined_taxid_locations_nt.json",), "json"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations NR", ("assembly/refined_taxid_locations_nr.json", "refined_taxid_locations_nr.json"), ("assembly/refined_taxid_locations_nr.json",), "json"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations genus NT", ("assembly/refined_taxid_locations_genus_nt.json", "refined_taxid_locations_genus_nt.json"), ("assembly/refined_taxid_locations_genus_nt.json",), "json"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations genus NR", ("assembly/refined_taxid_locations_genus_nr.json", "refined_taxid_locations_genus_nr.json"), ("assembly/refined_taxid_locations_genus_nr.json",), "json"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations family NT", ("assembly/refined_taxid_locations_family_nt.json", "refined_taxid_locations_family_nt.json"), ("assembly/refined_taxid_locations_family_nt.json",), "json"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations family NR", ("assembly/refined_taxid_locations_family_nr.json", "refined_taxid_locations_family_nr.json"), ("assembly/refined_taxid_locations_family_nr.json",), "json"),
    ArtifactSpec(140, "REFINED_TAXID", "refined taxid locations combined", ("assembly/refined_taxid_locations_combined.json", "refined_taxid_locations_combined.json"), ("assembly/refined_taxid_locations_combined.json",), "json"),

    # Coverage summary; directory contents are handled separately.
    ArtifactSpec(150, "COVERAGE_VIZ", "coverage viz summary", ("coverage_viz_summary.json",), ("coverage_viz_summary.json",), "json"),
)


# ---------------------------------------------------------------------------
# Production Phase 1 artifact names
# ---------------------------------------------------------------------------

PRODUCTION_PATTERNS: dict[str, tuple[str, ...]] = {
    "raw read count": ("fastqs.count",),
    "validation summary": ("validate_input_summary.json",),
    "validated read count": ("validate_input_out.count",),
    "ERCC Bowtie2 counts": ("bowtie2_ERCC_counts.tsv",),
    "ERCC filtered read count": ("bowtie2_ercc_filtered_out.count",),
    "fastp metrics": ("fastp.json",),
    "fastp output read count": ("fastp_out.count",),
    "Bowtie2 host filtered count": ("bowtie2_host_filtered_out.count",),
    "HISAT2 host filtered count": ("hisat2_host_filtered_out.count",),
    "host alignment": ("host_bt2_aligned_sorted.bam",),
    "Kallisto transcript abundance": ("reads_per_transcript.kallisto.tsv",),
    "ERCC transcript counts": ("ERCC_counts.tsv",),
    "transcript-to-gene mapping": ("transcript_to_gene_mapping.kallisto.tsv",),
    "duplicate clusters": ("clusters.csv",),
    "duplicate cluster sizes": ("duplicate_cluster_sizes.tsv",),
    "deduplicated read count": ("czid_dedup_out.count",),
    "subsampled read count": ("subsampled_out.count",),
    "NT raw m8": ("gsnap.m8",),
    "NT deduped m8": ("gsnap.deduped.m8",),
    "NT hit summary": ("gsnap.hitsummary.tab",),
    "NT counts": ("gsnap_counts_with_dcr.json",),
    "NR raw m8": ("rapsearch2.m8",),
    "NR deduped m8": ("rapsearch2.deduped.m8",),
    "NR hit summary": ("rapsearch2.hitsummary.tab",),
    "NR counts": ("rapsearch2_counts_with_dcr.json",),
    "combined initial taxon counts": ("taxon_counts_with_dcr.json",),
    "annotated merged reads": ("annotated_merged.fa",),
    "unidentified reads": ("unidentified.fa",),
    "taxid annotated FASTA": ("taxid_annot.fasta",),
    "taxid sorted NT": ("taxid_annot_sorted_nt.fasta",),
    "taxid sorted NR": ("taxid_annot_sorted_nr.fasta",),
    "taxid sorted genus NT": ("taxid_annot_sorted_genus_nt.fasta",),
    "taxid sorted genus NR": ("taxid_annot_sorted_genus_nr.fasta",),
    "taxid sorted family NT": ("taxid_annot_sorted_family_nt.fasta",),
    "taxid sorted family NR": ("taxid_annot_sorted_family_nr.fasta",),
    "taxid locations NT": ("taxid_locations_nt.json",),
    "taxid locations NR": ("taxid_locations_nr.json",),
    "taxid locations genus NT": ("taxid_locations_genus_nt.json",),
    "taxid locations genus NR": ("taxid_locations_genus_nr.json",),
    "taxid locations family NT": ("taxid_locations_family_nt.json",),
    "taxid locations family NR": ("taxid_locations_family_nr.json",),
    "taxid locations combined": ("taxid_locations_combined.json",),
    "contigs": ("contigs.fasta",),
    "all contigs": ("contigs_all.fasta",),
    "scaffolds": ("scaffolds.fasta",),
    "read-to-contig alignment": ("read-contig.sam",),
    "contig stats": ("contig_stats.json",),
    "contig coverage": ("contig_coverage.json",),
    "contig coverage summary": ("contig_coverage_summary.csv",),
    "NT contig blast m8": ("gsnap.blast.m8",),
    "NT contig top m8": ("gsnap.blast.top.m8",),
    "NT reassigned m8": ("gsnap.reassigned.m8",),
    "NT refined hit summary": ("gsnap.hitsummary2.tab",),
    "NT refined counts": ("refined_gsnap_counts_with_dcr.json",),
    "NT contig summary": ("gsnap_contig_summary.json",),
    "NR contig blast m8": ("rapsearch2.blast.m8",),
    "NR contig top m8": ("rapsearch2.blast.top.m8",),
    "NR reassigned m8": ("rapsearch2.reassigned.m8",),
    "NR refined hit summary": ("rapsearch2.hitsummary2.tab",),
    "NR refined counts": ("refined_rapsearch2_counts_with_dcr.json",),
    "NR contig summary": ("rapsearch2_contig_summary.json",),
    "merged refined m8": ("merged.m8",),
    "merged refined hit summary": ("merged.hitsummary2.tab",),
    "merged taxon counts": ("merged_taxon_counts_with_dcr.json",),
    "combined contig summary": ("combined_contig_summary.json",),
    "final refined taxon counts": ("refined_taxon_counts_with_dcr.json",),
    "refined annotated merged": ("refined_annotated_merged.fa",),
    "refined unidentified": ("refined_unidentified.fa",),
    "unique refined unidentified": ("unique_refined_unidentified.fa",),
    "refined taxid annotated": ("refined_taxid_annot.fasta",),
    "refined taxid sorted NT": ("refined_taxid_annot_sorted_nt.fasta",),
    "refined taxid sorted NR": ("refined_taxid_annot_sorted_nr.fasta",),
    "refined taxid sorted genus NT": ("refined_taxid_annot_sorted_genus_nt.fasta",),
    "refined taxid sorted genus NR": ("refined_taxid_annot_sorted_genus_nr.fasta",),
    "refined taxid sorted family NT": ("refined_taxid_annot_sorted_family_nt.fasta",),
    "refined taxid sorted family NR": ("refined_taxid_annot_sorted_family_nr.fasta",),
    "refined taxid locations NT": ("refined_taxid_locations_nt.json",),
    "refined taxid locations NR": ("refined_taxid_locations_nr.json",),
    "refined taxid locations genus NT": ("refined_taxid_locations_genus_nt.json",),
    "refined taxid locations genus NR": ("refined_taxid_locations_genus_nr.json",),
    "refined taxid locations family NT": ("refined_taxid_locations_family_nt.json",),
    "refined taxid locations family NR": ("refined_taxid_locations_family_nr.json",),
    "refined taxid locations combined": ("refined_taxid_locations_combined.json",),
    "coverage viz summary": ("coverage_viz_summary.json",),
}


def patterns_for(spec: ArtifactSpec, fmt: str, side: int) -> tuple[str, ...]:
    if fmt == "production" and spec.name in PRODUCTION_PATTERNS:
        return PRODUCTION_PATTERNS[spec.name]
    return spec.phase1 if side == 1 else spec.phase2


def compare_spec(spec: ArtifactSpec, sample: str, idx1: SampleIndex, idx2: SampleIndex,
                 pass_atol: float, warn_atol: float, nr_mode: str,
                 strict_missing: bool = False, fmt1: str = "wdl", fmt2: str = "rust") -> Result:
    p1, w1 = idx1.locate(patterns_for(spec, fmt1, 1), sample)
    p2, w2 = idx2.locate(patterns_for(spec, fmt2, 2), sample)
    warnings = [w for w in (w1, w2) if w]

    if p1 is None or p2 is None:
        missing = []
        if p1 is None:
            missing.append("phase1")
        if p2 is None:
            missing.append("phase2")
        if p1 is None and p2 is None:
            status = SKIP
            category = SKIPPED
            detail = "absent on both sides"
        else:
            # A one-sided artifact is a contract/layout difference unless strict
            # missing-artifact checking is explicitly requested. Keep it visible
            # as SKIP so it cannot masquerade as a biological divergence.
            status = FAIL if (spec.required and strict_missing) else SKIP
            category = MISSING if (spec.required and strict_missing) else SKIPPED
            detail = f"one-sided artifact missing in {','.join(missing)}"
            if spec.required and not strict_missing:
                detail += "; strict-missing disabled"
        return Result(
            sample, spec.stage_order, spec.stage, spec.name, status,
            str(p1 or ""), str(p2 or ""),
            detail + (f"; {'; '.join(warnings)}" if warnings else ""),
            category=category,
        )

    try:
        if spec.kind == "count":
            a = read_count_value(p1)
            b = read_count_value(p2)
            diff = abs(a - b)
            category = numeric_category(diff, pass_atol, warn_atol)
            status = status_for_category(category)
            details = f"category={category}, phase1={a:g}, phase2={b:g}, abs_diff={diff:g}"
            metrics = {"phase1": a, "phase2": b, "abs_diff": diff, "category": category}

        elif spec.kind in ("m8", "hitsummary", "unordered_lines"):
            fp1 = line_fingerprint(p1, skip_comments=(spec.kind == "m8"))
            fp2 = line_fingerprint(p2, skip_comments=(spec.kind == "m8"))
            equal = fp1 == fp2
            count_prop = record_count_discrepancy(fp1.count, fp2.count)
            count_category = proportion_category(count_prop)
            category = IDENTICAL if equal else SIGNIFICANT
            if spec.nr_backend_sensitive and nr_mode == "semantic" and not equal:
                category = WARNING
            status = status_for_category(category)
            details = (
                f"category={category}, phase1={fp1.short()}, phase2={fp2.short()}, "
                f"record_count_discrepancy={count_prop:.6f} ({count_category})"
            )
            if spec.nr_backend_sensitive and nr_mode == "semantic" and not equal:
                details += "; NR semantic mode: raw alignment difference is advisory"
            metrics = {
                "phase1_records": fp1.count,
                "phase2_records": fp2.count,
                "record_count_discrepancy": count_prop,
                "record_count_category": count_category,
                "semantic_fingerprint_equal": equal,
                "category": category,
            }

        elif spec.kind == "sequence":
            fp1 = sequence_fingerprint([p1])
            fp2 = sequence_fingerprint([p2])
            equal = fp1 == fp2
            count_prop = record_count_discrepancy(fp1.count, fp2.count)
            count_category = proportion_category(count_prop)
            category = IDENTICAL if equal else SIGNIFICANT
            status = status_for_category(category)
            details = (
                f"category={category}, phase1={fp1.short()}, phase2={fp2.short()}, "
                f"record_count_discrepancy={count_prop:.6f} ({count_category})"
            )
            metrics = {
                "phase1_records": fp1.count,
                "phase2_records": fp2.count,
                "record_count_discrepancy": count_prop,
                "record_count_category": count_category,
                "semantic_fingerprint_equal": equal,
                "category": category,
            }

        elif spec.kind == "json":
            status, details, metrics = compare_json_files(
                p1, p2, pass_atol, warn_atol, spec.ignore_json_keys
            )
            category = metrics.get("category", category_for_status(status))

        elif spec.kind == "ercc_counts":
            status, details, metrics = compare_tables(
                p1, p2, pass_atol, warn_atol,
                preferred_keys=("target_id",), fieldnames=("target_id", "count"),
            )
            category = metrics.get("category", category_for_status(status))

        elif spec.kind == "table":
            status, details, metrics = compare_tables(p1, p2, pass_atol, warn_atol)
            category = metrics.get("category", category_for_status(status))

        elif spec.kind == "kallisto":
            status, details, metrics = compare_tables(
                p1, p2, pass_atol, warn_atol, preferred_keys=("target_id",)
            )
            category = metrics.get("category", category_for_status(status))

        elif spec.kind == "alignment":
            status, details, metrics = compare_alignment_files(p1, p2)
            category = metrics.get("category", category_for_status(status))

        else:
            raise ValueError(f"Unknown comparison kind: {spec.kind}")

        if warnings:
            details += "; " + "; ".join(warnings)
        result = Result(
            sample, spec.stage_order, spec.stage, spec.name, status,
            str(p1), str(p2), details, metrics, category=category,
        )
        if spec.kind == "ercc_counts":
            result.metrics.update(ercc_magnitude(p1, p2))
        if RECORD_OVERLAP and spec.kind in ("m8", "hitsummary", "unordered_lines", "sequence"):
            result.metrics.update(disk_record_overlap(p1, p2, spec.kind))
        attach_checksums(result, p1, p2)
        cdetail = checksum_detail(result)
        if cdetail:
            result.details += "; " + cdetail
        return result

    except Exception as exc:
        result = Result(
            sample, spec.stage_order, spec.stage, spec.name, FAIL,
            str(p1), str(p2), f"comparison error: {type(exc).__name__}: {exc}",
            category=SIGNIFICANT,
        )
        try:
            attach_checksums(result, p1, p2)
        except Exception:
            pass
        return result


# ---------------------------------------------------------------------------
# Special cross-format / directory checks
# ---------------------------------------------------------------------------


def compare_validated_reads(sample: str, idx1: SampleIndex, idx2: SampleIndex) -> Result:
    p1_r1, _ = idx1.locate(("valid_input1.fastq", "valid_input1.fq", "valid_input1.fastq.gz"), sample)
    p1_r2, _ = idx1.locate(("valid_input2.fastq", "valid_input2.fq", "valid_input2.fastq.gz"), sample)
    p2, _ = idx2.locate(("{sample}_validated.fq.gz", "{sample}_validated.fastq.gz", "*_validated.fq.gz", "*_validated.fastq.gz"), sample)

    if p1_r1 is None or p2 is None:
        if p1_r1 is None and p2 is None:
            status = SKIP
            category = SKIPPED
            detail = "validated read artifacts absent on both sides"
        else:
            status = FAIL
            category = MISSING
            detail = f"validated read artifact missing in {'phase1' if p1_r1 is None else 'phase2'}"
        return Result(
            sample, 10, "INPUT_QC", "validated reads (sequence-level)", status,
            str(p1_r1 or ""), str(p2 or ""), detail, category=category,
        )
    try:
        phase1_paths = [p1_r1] + ([p1_r2] if p1_r2 else [])
        fp1 = sequence_fingerprint(phase1_paths)
        fp2 = sequence_fingerprint([p2])
        equal = fp1 == fp2
        count_prop = record_count_discrepancy(fp1.count, fp2.count)
        count_category = proportion_category(count_prop)
        category = IDENTICAL if equal else SIGNIFICANT
        status = status_for_category(category)
        result = Result(
            sample, 10, "INPUT_QC", "validated reads (sequence-level)", status,
            ",".join(str(p) for p in phase1_paths), str(p2),
            f"category={category}, phase1={fp1.short()}, phase2={fp2.short()}, "
            f"record_count_discrepancy={count_prop:.6f} ({count_category})",
            {
                "phase1_records": fp1.count,
                "phase2_records": fp2.count,
                "record_count_discrepancy": count_prop,
                "record_count_category": count_category,
                "semantic_fingerprint_equal": equal,
                "category": category,
            },
            category=category,
        )
        # Raw SHA is retained for provenance, but equality is not meaningful here
        # because Phase 1 is split R1/R2 FASTQ and Phase 2 is interleaved gzip.
        result.phase1_sha256 = checksum_manifest(phase1_paths)
        result.phase2_sha256 = file_sha256(p2)
        result.sha256_equal = None
        result.details += "; raw_sha256 retained (cross-format; equality not applicable)"
        return result
    except Exception as exc:
        return Result(
            sample, 10, "INPUT_QC", "validated reads (sequence-level)", FAIL,
            str(p1_r1), str(p2), f"comparison error: {exc}", category=SIGNIFICANT,
        )


def compare_subsampled_reads(sample: str, idx1: SampleIndex, idx2: SampleIndex) -> list[Result]:
    results: list[Result] = []
    for mate, p1_patterns, p2_patterns in (
        ("R1", ("subsampled_1.fa", "subsampled_1.fasta"), ("nonhost_R1.fastq", "nonhost_R1.fq", "nonhost_R1.fastq.gz")),
        ("R2", ("subsampled_2.fa", "subsampled_2.fasta"), ("nonhost_R2.fastq", "nonhost_R2.fq", "nonhost_R2.fastq.gz")),
    ):
        p1, _ = idx1.locate(p1_patterns, sample)
        p2, _ = idx2.locate(p2_patterns, sample)
        if p1 is None and p2 is None and mate == "R2":
            results.append(Result(
                sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", SKIP,
                details="both sides absent (likely single-end sample)", category=SKIPPED,
            ))
            continue
        if p1 is None or p2 is None:
            results.append(Result(
                sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", FAIL,
                str(p1 or ""), str(p2 or ""),
                f"missing in {'phase1' if p1 is None else 'phase2'}", category=MISSING,
            ))
            continue
        try:
            fp1 = sequence_fingerprint([p1])
            fp2 = sequence_fingerprint([p2])
            equal = fp1 == fp2
            count_prop = record_count_discrepancy(fp1.count, fp2.count)
            count_category = proportion_category(count_prop)
            category = IDENTICAL if equal else SIGNIFICANT
            status = status_for_category(category)
            result = Result(
                sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", status,
                str(p1), str(p2),
                f"category={category}, ID+sequence multiset phase1={fp1.short()}, phase2={fp2.short()}, "
                f"record_count_discrepancy={count_prop:.6f} ({count_category})",
                {
                    "phase1_records": fp1.count,
                    "phase2_records": fp2.count,
                    "record_count_discrepancy": count_prop,
                    "semantic_fingerprint_equal": equal,
                    "category": category,
                },
                category=category,
            )
            attach_checksums(result, p1, p2)
            # FASTA vs FASTQ representation is expected to differ byte-for-byte;
            # semantic equality remains the validation criterion.
            if result.sha256_equal is False:
                result.details += "; " + checksum_detail(result)
            results.append(result)
        except Exception as exc:
            results.append(Result(
                sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", FAIL,
                str(p1), str(p2), f"comparison error: {exc}", category=SIGNIFICANT,
            ))
    return results


def compare_coverage_viz(sample: str, idx1: SampleIndex, idx2: SampleIndex,
                         pass_atol: float, warn_atol: float, skip: bool) -> Result:
    if skip:
        return Result(
            sample, 150, "COVERAGE_VIZ", "per-accession coverage JSONs", SKIP,
            details="disabled by --skip-coverage-viz", category=SKIPPED,
        )

    files1 = idx1.matching_files("coverage_viz/*_coverage_viz.json")
    files2 = idx2.matching_files("coverage_viz/*_coverage_viz.json")
    if not files1 and not files2:
        return Result(
            sample, 150, "COVERAGE_VIZ", "per-accession coverage JSONs", SKIP,
            details="coverage_viz files absent on both sides", category=SKIPPED,
        )
    if not files1 or not files2:
        return Result(
            sample, 150, "COVERAGE_VIZ", "per-accession coverage JSONs", FAIL,
            details=f"files phase1={len(files1)}, phase2={len(files2)}", category=MISSING,
        )

    k1, k2 = set(files1), set(files2)
    common = sorted(k1 & k2)
    only1 = sorted(k1 - k2)
    only2 = sorted(k2 - k1)
    set_prop = discrepancy_proportion(len(only1), len(only2), len(common))
    category = proportion_category(set_prop)
    content_equivalent = 0
    content_warning = 0
    content_significant = 0
    examples: list[str] = []
    max_diff = 0.0

    for name in common:
        try:
            s, details, metrics = compare_json_files(files1[name], files2[name], pass_atol, warn_atol)
            cat = metrics.get("category", category_for_status(s))
        except Exception as exc:
            s, details, metrics, cat = FAIL, f"comparison error: {exc}", {}, SIGNIFICANT
        if cat == EQUIVALENT:
            content_equivalent += 1
        elif cat == WARNING:
            content_warning += 1
        elif cat in (SIGNIFICANT, MISSING):
            content_significant += 1
            if len(examples) < 5:
                examples.append(f"{name}: {details}")
        category = worse_category(category, cat)
        max_diff = max(max_diff, float(metrics.get("max_abs_diff", 0.0) or 0.0))

    union = len(k1 | k2)
    jaccard = len(common) / union if union else 1.0
    status = status_for_category(category)
    details = (
        f"category={category}, files phase1={len(k1)}, phase2={len(k2)}, common={len(common)}, "
        f"only_phase1={len(only1)}, only_phase2={len(only2)}, "
        f"file_discrepancy={set_prop:.6f}, jaccard={jaccard:.6f}, "
        f"content_equivalent={content_equivalent}, content_warning={content_warning}, "
        f"content_significant={content_significant}, max_abs_diff={max_diff:g}"
    )
    if examples:
        details += "; examples: " + " || ".join(examples)
    return Result(
        sample, 150, "COVERAGE_VIZ", "per-accession coverage JSONs", status,
        details=details,
        metrics={
            "phase1_files": len(k1),
            "phase2_files": len(k2),
            "common": len(common),
            "only_phase1": len(only1),
            "only_phase2": len(only2),
            "file_discrepancy_proportion": set_prop,
            "jaccard": jaccard,
            "content_equivalent": content_equivalent,
            "content_warning": content_warning,
            "content_significant": content_significant,
            "max_abs_diff": max_diff,
            "category": category,
        },
        category=category,
    )


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------


def effective_category(r: Result) -> str:
    if r.category:
        return r.category
    if r.sha256_equal is True:
        return IDENTICAL
    return category_for_status(r.status)


def stage_statuses(results: Sequence[Result]) -> list[tuple[int, str, str]]:
    by_stage: dict[tuple[int, str], str] = {}
    for r in results:
        key = (r.stage_order, r.stage)
        if key not in by_stage or STAGE_STATUS_RANK[r.status] > STAGE_STATUS_RANK[by_stage[key]]:
            by_stage[key] = r.status
    return [(order, stage, status) for (order, stage), status in sorted(by_stage.items())]


def first_by_categories(results: Sequence[Result], categories: set[str]) -> Optional[Result]:
    for r in sorted(results, key=lambda x: (x.stage_order, x.check)):
        if effective_category(r) in categories:
            return r
    return None


def first_divergence(results: Sequence[Result]) -> Optional[Result]:
    return first_by_categories(results, {SIGNIFICANT, MISSING})


def print_sample_report(sample, p1, p2, results):
    print(f"\nSAMPLE {sample} | magnitude-first comparison")
    for r in sorted(results, key=lambda r: (r.stage_order, r.check)):
        if r.check in TRAJECTORY_CHECKS:
            print(f"  {r.stage}: {magnitude_phrase(r)}")
    errors=[r for r in results if 'comparison error:' in r.details]
    for r in errors: print(f"  COMPARISON ERROR {r.check}: {r.details}")


def write_reports(outdir: Path, all_results: Sequence[Result], pairs_meta: list[dict[str, Any]],
                  pairing_errors: Sequence[str], pass_atol: float, warn_atol: float,
                  strict_missing: bool = False) -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    fields = [
        "sample", "stage_order", "stage", "check", "status", "category",
        "phase1_path", "phase2_path",
        "phase1_sha256", "phase2_sha256", "sha256_equal",
        "details", "metrics_json",
    ]
    with open(outdir / "checks.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in all_results:
            row = asdict(r)
            if not row.get("category"):
                row["category"] = effective_category(r)
            row["metrics_json"] = json.dumps(row.pop("metrics"), sort_keys=True)
            w.writerow(row)

    summary_rows: list[dict[str, Any]] = []
    samples = sorted({r.sample for r in all_results})
    for sample in samples:
        rs = [r for r in all_results if r.sample == sample]
        significant = first_by_categories(rs, {SIGNIFICANT, MISSING})
        material = first_by_categories(rs, {WARNING, SIGNIFICANT, MISSING})
        nonident = first_by_categories(rs, {EQUIVALENT, WARNING, SIGNIFICANT, MISSING})
        counts = Counter(r.status for r in rs)
        cat_counts = Counter(effective_category(r) for r in rs)
        overall = FAIL if counts[FAIL] else WARN if counts[WARN] else PASS
        summary_rows.append({
            "sample": sample,
            "overall": overall,
            "pass": counts[PASS],
            "warn": counts[WARN],
            "fail": counts[FAIL],
            "skip": counts[SKIP],
            "identical": cat_counts[IDENTICAL],
            "equivalent": cat_counts[EQUIVALENT],
            "warning": cat_counts[WARNING],
            "significant": cat_counts[SIGNIFICANT],
            "missing": cat_counts[MISSING],
            "skipped": cat_counts[SKIPPED],
            "first_nonidentical_stage": nonident.stage if nonident else "",
            "first_nonidentical_check": nonident.check if nonident else "",
            "first_material_stage": material.stage if material else "",
            "first_material_check": material.check if material else "",
            "first_significant_stage": significant.stage if significant else "",
            "first_significant_check": significant.check if significant else "",
            "first_significant_details": significant.details if significant else "",
        })

    summary_fields = [
        "sample", "overall", "pass", "warn", "fail", "skip",
        "identical", "equivalent", "warning", "significant", "missing", "skipped",
        "first_nonidentical_stage", "first_nonidentical_check",
        "first_material_stage", "first_material_check",
        "first_significant_stage", "first_significant_check", "first_significant_details",
    ]
    with open(outdir / "summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=summary_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    payload = {
        "missing_artifact_policy": "strict" if strict_missing else "skip_one_sided",
        "thresholds": {
            "numeric_equivalent_max_abs_diff": pass_atol,
            "numeric_warning_max_abs_diff": warn_atol,
            "membership_equivalent_max_proportion_exclusive": 0.05,
            "membership_warning_max_proportion_exclusive": 0.10,
        },
        "pairs": pairs_meta,
        "pairing_errors": list(pairing_errors),
        "summary": summary_rows,
        "checks": [asdict(r) | {"category": effective_category(r)} for r in all_results],
    }
    with open(outdir / "report.json", "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, sort_keys=True)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def detect_nr_mode(requested: str, idx2: SampleIndex) -> str:
    if requested != "auto":
        return requested

    # Native filenames are the quickest signal, but Phase 2 intentionally emits
    # CZ ID-compatible names (e.g. rapsearch2.m8) even when MMseqs is the backend.
    if any("mmseqs" in p.name.lower() for p in idx2.files):
        return "semantic"

    # Inspect a bounded prefix of the Rust logs for backend evidence.  Do not read
    # arbitrarily large logs into memory.
    for name in ("out.txt", "err.txt"):
        for path in idx2.by_basename.get(name, []):
            try:
                with open(path, "rb") as fh:
                    remaining = 8 * 1024 * 1024
                    while remaining > 0:
                        chunk = fh.read(min(1024 * 1024, remaining))
                        if not chunk:
                            break
                        lower = chunk.lower()
                        if b"mmseqs" in lower:
                            return "semantic"
                        remaining -= len(chunk)
            except OSError:
                pass

    return "strict"


def compare_subsampled_reads_formats(sample: str, idx1: SampleIndex, idx2: SampleIndex,
                                     fmt1: str, fmt2: str) -> list[Result]:
    """Compare the common subsampling checkpoint across WDL/production/Rust layouts."""
    side_patterns = {
        "wdl": {
            "R1": ("subsampled_1.fa", "subsampled_1.fasta"),
            "R2": ("subsampled_2.fa", "subsampled_2.fasta"),
        },
        "production": {
            "R1": ("subsampled_1.fa", "subsampled_1.fasta"),
            "R2": ("subsampled_2.fa", "subsampled_2.fasta"),
        },
        "rust": {
            "R1": ("nonhost_R1.fastq", "nonhost_R1.fq", "nonhost_R1.fastq.gz"),
            "R2": ("nonhost_R2.fastq", "nonhost_R2.fq", "nonhost_R2.fastq.gz"),
        },
    }
    results: list[Result] = []
    for mate in ("R1", "R2"):
        p1, _ = idx1.locate(side_patterns[fmt1][mate], sample)
        p2, _ = idx2.locate(side_patterns[fmt2][mate], sample)
        if p1 is None and p2 is None and mate == "R2":
            results.append(Result(sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", SKIP,
                                  details="both sides absent (likely single-end sample)", category=SKIPPED))
            continue
        if p1 is None or p2 is None:
            results.append(Result(sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", SKIP,
                                  str(p1 or ""), str(p2 or ""),
                                  f"not available in {'phase1' if p1 is None else 'phase2'} layout; skipped",
                                  category=SKIPPED))
            continue
        try:
            fp1 = sequence_fingerprint([p1])
            fp2 = sequence_fingerprint([p2])
            equal = fp1 == fp2
            prop = record_count_discrepancy(fp1.count, fp2.count)
            count_category = proportion_category(prop)
            category = IDENTICAL if equal else SIGNIFICANT
            status = status_for_category(category)
            result = Result(
                sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", status,
                str(p1), str(p2),
                f"category={category}, phase1={fp1.short()}, phase2={fp2.short()}, "
                f"record_count_discrepancy={prop:.6f} ({count_category})",
                {"phase1_records": fp1.count, "phase2_records": fp2.count,
                 "record_count_discrepancy": prop, "record_count_category": count_category,
                 "semantic_fingerprint_equal": equal, "category": category},
                category=category,
            )
            attach_checksums(result, p1, p2)
            result.details += "; " + checksum_detail(result)
            results.append(result)
        except Exception as exc:
            results.append(Result(sample, 50, "DEDUP_SUBSAMPLE", f"subsampled reads {mate}", FAIL,
                                  str(p1), str(p2), f"comparison error: {exc}", category=SIGNIFICANT))
    return results


def compare_validated_reads_if_available(sample: str, idx1: SampleIndex, idx2: SampleIndex, fmt1: str, fmt2: str) -> Result:
    """The sequence-level validated-read FASTQ is exposed by WDL but not by the production bundle."""
    if fmt1 == "wdl" and fmt2 == "rust":
        return compare_validated_reads(sample, idx1, idx2)
    return Result(sample, 10, "INPUT_QC", "validated reads (sequence-level)", SKIP,
                  details=f"sequence-level validated FASTQ not part of {fmt1}->{fmt2} comparison contract",
                  category=SKIPPED)


def validate_web_export_to_rust(sample: str, idx1: SampleIndex, idx2: SampleIndex,
                                args: argparse.Namespace) -> list[Result]:
    """
    Limited compatibility mode for a SeqToID/CZ ID web export.

    The web package is not a raw pipeline-output tree, so absence of WDL
    intermediates must never be reported as pipeline divergence.  Only artifacts
    with an established direct semantic counterpart are compared here.
    """
    results: list[Result] = []

    # Kallisto is a genuine direct counterpart in the web export.
    web_kallisto = ArtifactSpec(
        40, "KALLISTO", "Kallisto transcript abundance (web export)",
        ("*_reads_per_transcript.kallisto.tsv", "reads_per_transcript.kallisto.tsv"),
        ("reads_per_transcript.kallisto.tsv",),
        "kallisto",
    )
    results.append(compare_spec(
        web_kallisto, sample, idx1, idx2,
        args.pass_atol, args.warn_atol, detect_nr_mode(args.nr_mode, idx2), args.strict_missing,
    ))

    # Explicitly explain why this mode is not a substitute for WDL-vs-Rust.
    results.append(Result(
        sample, 5, "FORMAT_SCOPE", "web export validation scope", SKIP,
        details=(
            "SeqToID web exports omit most raw WDL checkpoints. "
            "Pipeline-level validation requires --phase1-format wdl; "
            "web-export mode intentionally does not mark absent WDL artifacts as failures."
        ),
    ))
    return sorted(results, key=lambda r: (r.stage_order, r.check))


def validate_sample(sample: str, p1_dir: Path, p2_dir: Path, args: argparse.Namespace) -> tuple[list[Result], str, str]:
    idx1 = SampleIndex(p1_dir)
    idx2 = SampleIndex(p2_dir)

    fmt1, ok1, evidence1 = resolve_format(idx1, args.phase1_format)
    fmt2, ok2, evidence2 = resolve_format(idx2, args.phase2_format)

    if not ok1 or not ok2:
        problems = []
        if not ok1:
            problems.append(f"phase1 requested={args.phase1_format}: {evidence1}")
        if not ok2:
            problems.append(f"phase2 requested={args.phase2_format}: {evidence2}")
        result = Result(
            sample, 0, "FORMAT", "directory layout", FAIL,
            str(p1_dir), str(p2_dir), "; ".join(problems),
            {"phase1_format": fmt1, "phase2_format": fmt2},
            category=SIGNIFICANT,
        )
        return [result], fmt1, fmt2

    if {fmt1, fmt2} <= {"wdl", "production", "rust"}:
        nr_mode = detect_nr_mode(args.nr_mode, idx2 if fmt2 == "rust" else idx1)
        results: list[Result] = []
        results.append(compare_validated_reads_if_available(sample, idx1, idx2, fmt1, fmt2))
        for spec in SPECS:
            results.append(compare_spec(
                spec, sample, idx1, idx2,
                args.pass_atol, args.warn_atol, nr_mode, args.strict_missing, fmt1, fmt2,
            ))
        results.extend(compare_subsampled_reads_formats(sample, idx1, idx2, fmt1, fmt2))
        results.append(compare_coverage_viz(
            sample, idx1, idx2, args.pass_atol, args.warn_atol, args.skip_coverage_viz,
        ))
        return sorted(results, key=lambda r: (r.stage_order, r.check)), fmt1, fmt2

    if fmt1 == "web-export" and fmt2 == "rust":
        return validate_web_export_to_rust(sample, idx1, idx2, args), fmt1, fmt2

    result = Result(
        sample, 0, "FORMAT", "supported layout pair", FAIL,
        str(p1_dir), str(p2_dir),
        f"unsupported comparison pair: phase1={fmt1}, phase2={fmt2}; "
        "supported pairs are wdl->rust, production->rust, wdl->production, and production->wdl",
        {"phase1_format": fmt1, "phase2_format": fmt2},
        category=SIGNIFICANT,
    )
    return [result], fmt1, fmt2

def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Compare Phase 1 CZ ID short-read outputs to Phase 2 Rust outputs sample-by-sample."
    )
    p.add_argument("phase1_root", type=Path, help="Root containing Phase 1 sample directories")
    p.add_argument("phase2_root", type=Path, help="Root containing Phase 2 sample directories")
    p.add_argument(
        "--phase1-format", choices=("auto", "wdl", "production", "web-export"), default="auto",
        help=(
            "Phase 1 directory layout: wdl for full MiniWDL outputs, production for the "
            "root-level production Results bundle, web-export for the legacy limited web export, "
            "or auto to detect (default: auto)"
        ),
    )
    p.add_argument(
        "--phase2-format", choices=("auto", "rust", "production", "wdl"), default="auto",
        help="Comparison root layout; rust, production, or wdl are supported (default: auto)",
    )
    p.add_argument(
        "-o", "--outdir", type=Path, default=Path("validation-results"),
        help="Report directory (default: validation-results)",
    )
    p.add_argument(
        "--pass-atol", type=float, default=0.005,
        help="Absolute numeric difference considered equivalent/PASS (default: 0.005; legacy threshold)",
    )
    p.add_argument(
        "--warn-atol", type=float, default=0.05,
        help="Absolute numeric difference considered warning rather than significant/FAIL (default: 0.05; legacy threshold)",
    )
    p.add_argument(
        "--nr-mode", choices=("auto", "strict", "semantic"), default="auto",
        help=(
            "NR alignment comparison: strict requires identical alignment-record multisets; "
            "semantic turns raw NR alignment differences into WARN so downstream taxon/count "
            "checks determine parity. auto selects semantic if Phase 2 appears to contain MMseqs artifacts."
        ),
    )
    p.add_argument(
        "--skip-coverage-viz", action="store_true",
        help="Skip potentially expensive per-accession coverage_viz JSON comparisons",
    )
    p.add_argument(
        "--strict-missing", action="store_true",
        help=(
            "Treat one-sided artifacts as FAIL. By default, artifacts present on only "
            "one side are SKIPped because WDL/Rust directory contracts are not guaranteed "
            "to be one-to-one."
        ),
    )
    p.add_argument("--record-overlap", action="store_true",
        help="Measure exact normalized-record multiset overlap for m8/hitsummary/sequence artifacts using temporary SQLite disk space; can be slow and disk-intensive")
    return p.parse_args(argv)



RECORD_OVERLAP = False

# Magnitude-first reporting. Percentages use Phase 1 as the reference denominator.
def count_metrics(a, b):
    delta = b - a
    return {"phase1_count": a, "phase2_count": b, "signed_delta": delta,
            "absolute_delta": abs(delta),
            "signed_percent_vs_phase1": 100 * delta / a if a else (0.0 if b == 0 else None),
            "absolute_percent_vs_phase1": 100 * abs(delta) / a if a else (0.0 if b == 0 else None),
            "symmetric_percent": 200 * abs(delta) / (abs(a) + abs(b)) if a or b else 0.0}


def ercc_magnitude(p1, p2):
    def load(p):
        out = {}
        with open_text(p) as f:
            for line in f:
                if not line.strip(): continue
                fields = line.split()
                if len(fields) != 2 or not re.fullmatch(r'ERCC-\d{5}', fields[0]):
                    raise ValueError('Expected headerless ERCC target/count table')
                if fields[0] in out: raise ValueError('Duplicate ERCC target')
                out[fields[0]] = int(fields[1])
        return out
    a, b = load(p1), load(p2)
    keys = set(a) | set(b)
    l1 = sum(abs(a.get(k, 0) - b.get(k, 0)) for k in keys)
    total = sum(a.values())
    return dict(count_metrics(total, sum(b.values())),
                measurement='ERCC assigned-count total (not unique reads)',
                ercc_l1_absolute=l1,
                ercc_l1_percent_vs_phase1=100*l1/total if total else (0.0 if not l1 else None),
                targets_phase1=len(a), targets_phase2=len(b),
                targets_changed=sum(a.get(k, 0) != b.get(k, 0) for k in keys))


def disk_record_overlap(p1, p2, kind):
    """Exact normalized-record multiset overlap, disk-backed and duplicate-aware.

    Does not equate alignment rows with unique reads. SHA256 is used as a
    compact record key; equality is subject to the usual hash-collision caveat.
    """
    import sqlite3, tempfile
    with tempfile.TemporaryDirectory(prefix='shortread-overlap-') as tmp:
        db = sqlite3.connect(str(Path(tmp)/'records.sqlite'))
        try:
            db.execute('PRAGMA journal_mode=OFF')
            db.execute('PRAGMA synchronous=OFF')
            db.execute('PRAGMA temp_store=FILE')
            db.execute('CREATE TABLE records (h BLOB PRIMARY KEY, a INTEGER DEFAULT 0, b INTEGER DEFAULT 0) WITHOUT ROWID')
            for path, col in ((p1, 'a'), (p2, 'b')):
                if kind == 'sequence': records = iter_sequence_records(path)
                else: records = iter_nonempty_lines(path, skip_comments=(kind == 'm8'))
                sql = f'INSERT INTO records(h,{col}) VALUES (?,1) ON CONFLICT(h) DO UPDATE SET {col}={col}+1'
                batch = []
                for record in records:
                    batch.append((hashlib.sha256(record).digest(),))
                    if len(batch) == 10000:
                        db.executemany(sql, batch); batch.clear()
                if batch: db.executemany(sql, batch)
                db.commit()
            common, n1, n2 = db.execute('SELECT COALESCE(SUM(MIN(a,b)),0), COALESCE(SUM(a),0), COALESCE(SUM(b),0) FROM records').fetchone()
            union = n1+n2-common
            return {'common_records': common, 'phase1_only_records': n1-common,
                    'phase2_only_records': n2-common,
                    'record_multiset_jaccard': common/union if union else 1.0,
                    'record_content_discrepancy_percent': 100*(union-common)/union if union else 0.0,
                    'overlap_method': 'disk-backed normalized-record SHA256 multiset'}
        finally: db.close()


def magnitude_for_result(r):
    m = r.metrics
    if r.status == SKIP or 'comparison error:' in r.details:
        return {'measurement': 'unavailable', 'note': r.details}
    if 'phase1_count' in m: return m
    if 'phase1' in m and 'phase2' in m:
        return dict(count_metrics(m['phase1'], m['phase2']), measurement='reported count')
    if 'phase1_records' in m and 'phase2_records' in m:
        return dict(count_metrics(m['phase1_records'], m['phase2_records']),
                    measurement='records (alignment rows are not unique reads)',
                    **{k: m[k] for k in ('semantic_fingerprint_equal', 'common_records',
                       'phase1_only_records', 'phase2_only_records', 'record_multiset_jaccard',
                       'record_content_discrepancy_percent') if k in m})
    return {'measurement': 'structured content; see checks.tsv metrics_json'}


def magnitude_phrase(r):
    m = magnitude_for_result(r)
    if m['measurement'] == 'unavailable': return r.check + ': unavailable'
    pct = m.get('absolute_percent_vs_phase1')
    if 'phase1_count' in m:
        if pct == 0: text = r.check + ': same count'
        elif pct is None: text = r.check + ': Phase 1 zero; percentage undefined'
        else:
            direction = 'more' if m['signed_delta'] > 0 else 'fewer'
            text = f'{r.check}: {pct:.3g}% {direction}'
        text += f" ({m['phase1_count']:,} -> {m['phase2_count']:,})"
        if 'ercc_l1_percent_vs_phase1' in m:
            l1 = m['ercc_l1_percent_vs_phase1']
            text += f'; per-target L1 difference {l1:.3g}%' if l1 is not None else '; per-target L1 percentage undefined'
        content = m.get('semantic_fingerprint_equal')
        if content is True: text += '; normalized content identical'
        elif content is False:
            cp = m.get('record_content_discrepancy_percent')
            text += (f'; record-content discrepancy {cp:.3g}%' if cp is not None
                     else '; content differs (extent not measured; use --record-overlap)')
        return text
    return r.check + ': structured-content comparison (see detailed metrics)'


TRAJECTORY_CHECKS = (
    'raw read count', 'validated read count', 'ERCC Bowtie2 counts',
    'ERCC filtered read count', 'fastp output read count',
    'Bowtie2 host filtered count', 'HISAT2 host filtered count',
    'deduplicated read count', 'subsampled read count',
    'NT raw m8', 'NT deduped m8', 'NR raw m8', 'NR deduped m8')


def write_magnitude_reports(outdir, results):
    fields = ['sample','stage','check','measurement','phase1_count','phase2_count',
              'signed_delta','absolute_delta','signed_percent_vs_phase1',
              'absolute_percent_vs_phase1','symmetric_percent','semantic_fingerprint_equal',
              'common_records','phase1_only_records','phase2_only_records',
              'record_multiset_jaccard','record_content_discrepancy_percent',
              'ercc_l1_absolute','ercc_l1_percent_vs_phase1','targets_changed','note']
    rows = []
    for r in results:
        m = magnitude_for_result(r)
        rows.append(dict(sample=r.sample, stage=r.stage, check=r.check, **{k:v for k,v in m.items() if k in fields}))
    with open(outdir/'stage_metrics.tsv','w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t'); w.writeheader(); w.writerows(rows)
    with open(outdir/'trajectories.txt','w',encoding='utf-8') as f:
        f.write('Percent change denominator: Phase 1. Positive = more in Phase 2.\n'
                'ERCC total counts and per-target L1 are separate measurements.\n'
                'Alignment rows are not unique reads. Equal counts do not imply equal content.\n\n')
        for sample in sorted({r.sample for r in results}):
            lookup={r.check:r for r in results if r.sample==sample}
            line=sample+': '+' -> '.join(magnitude_phrase(lookup[k]) for k in TRAJECTORY_CHECKS if k in lookup)
            f.write(line+'\n\n'); print('\nTRAJECTORY '+line)
    with open(outdir/'sample_variation.tsv','w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=['check','samples_measured','min_abs_percent','median_abs_percent','max_abs_percent','largest_difference_sample'],delimiter='\t'); w.writeheader()
        import statistics
        for check in TRAJECTORY_CHECKS:
            values=[(r['absolute_percent_vs_phase1'],r['sample']) for r in rows if r['check']==check and r.get('absolute_percent_vs_phase1') is not None]
            if values:
                vals=[v for v,_ in values]; largest=max(values)
                w.writerow(dict(check=check,samples_measured=len(vals),min_abs_percent=min(vals),median_abs_percent=statistics.median(vals),max_abs_percent=max(vals),largest_difference_sample=largest[1]))


def main(argv: Optional[Sequence[str]] = None) -> int:
    global RECORD_OVERLAP
    args = parse_args(argv)
    RECORD_OVERLAP = args.record_overlap
    root1 = args.phase1_root.resolve()
    root2 = args.phase2_root.resolve()

    try:
        pairs, pairing_errors = pair_samples(root1, root2)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    print("Short-read pipeline validation")
    print(f"  Phase 1 root: {root1}")
    print(f"  Phase 1 format: {args.phase1_format}")
    print(f"  Phase 2 root: {root2}")
    print(f"  Phase 2 format: {args.phase2_format}")
    print(f"  Matched samples: {len(pairs)}")
    for key, p1, p2, warnings in pairs:
        print(f"    {key}: {p1.name}  <->  {p2.name}")
        for w in warnings:
            print(f"      WARN pairing: {w}")
    for err in pairing_errors:
        print(f"  FAIL pairing: {err}")

    if not pairs:
        print("ERROR: no matched sample directories found", file=sys.stderr)
        return 2

    all_results: list[Result] = []
    pairs_meta: list[dict[str, Any]] = []

    for sample, p1, p2, warnings in pairs:
        results, fmt1, fmt2 = validate_sample(sample, p1, p2, args)
        all_results.extend(results)
        pairs_meta.append({
            "sample": sample,
            "phase1_dir": str(p1),
            "phase2_dir": str(p2),
            "phase1_format": fmt1,
            "phase2_format": fmt2,
            "pairing_warnings": warnings,
        })
        print(f"\n  Layouts for {sample}: phase1={fmt1}, phase2={fmt2}")
        print_sample_report(sample, p1, p2, results)

    write_reports(
        args.outdir, all_results, pairs_meta, pairing_errors,
        args.pass_atol, args.warn_atol, args.strict_missing,
    )

    write_magnitude_reports(args.outdir, all_results)
    counts = Counter(r.status for r in all_results)
    cat_counts = Counter(effective_category(r) for r in all_results)
    print(f"\n{'=' * 100}")
    print(
        f"SECONDARY LEGACY GATES checks={len(all_results)} PASS={counts[PASS]} WARN={counts[WARN]} "
        f"FAIL={counts[FAIL]} SKIP={counts[SKIP]}"
    )
    print(
        "CATEGORIES "
        f"identical={cat_counts[IDENTICAL]} equivalent={cat_counts[EQUIVALENT]} "
        f"warning={cat_counts[WARNING]} significant={cat_counts[SIGNIFICANT]} "
        f"missing={cat_counts[MISSING]} skipped={cat_counts[SKIPPED]}"
    )
    print(f"Reports: {args.outdir.resolve()}")

    if pairing_errors or counts[FAIL]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
