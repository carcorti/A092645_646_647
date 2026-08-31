#!/usr/bin/env python3
"""Fail-closed structural and arithmetic audit of the public package."""

from __future__ import annotations

from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parent.parent
SOURCE_HASH = "68d9a89319af2b017c409fe6abef89600805f586a2226db74472a24ab7a0a1e9"
BINARY_HASH = "01c760475e956309b1502959851a0389b29da68c037499ca2c7230a43c460be0"
GROUP_COLUMNS = [
    "unit_id", "low", "high", "status", "delta645", "delta646",
    "primes", "anchors", "first_valid", "first_prime", "last_valid",
    "last_prime", "elapsed_ns", "stop_reason",
]


def fail(message: str) -> None:
    raise ValueError(message)


def digest(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def check_global_checksums() -> None:
    manifest = ROOT / "SHA256SUMS"
    listed: dict[str, str] = {}
    for number, line in enumerate(manifest.read_text(encoding="ascii").splitlines(), 1):
        fields = line.split("  ", 1)
        if len(fields) != 2 or len(fields[0]) != 64:
            fail(f"malformed SHA256SUMS row {number}")
        expected, relative = fields
        if relative in listed or relative.startswith("/") or ".." in Path(relative).parts:
            fail(f"unsafe or duplicate SHA256SUMS path: {relative}")
        path = ROOT / relative
        if not path.is_file() or digest(path) != expected:
            fail(f"global checksum mismatch: {relative}")
        listed[relative] = expected

    ignored_names = {
        "SHA256SUMS", "a092645_a092646", ".gcc-check", ".clang-check",
        ".asan", ".ubsan", ".tsan",
    }
    actual: set[str] = set()
    for path in ROOT.rglob("*"):
        if not path.is_file() or ".git" in path.parts or "__pycache__" in path.parts:
            continue
        if path.name in ignored_names or path.suffix in {".aux", ".log", ".out", ".pyc"}:
            continue
        actual.add(str(path.relative_to(ROOT)))
    if set(listed) != actual:
        fail(
            "SHA256SUMS coverage mismatch: "
            f"missing={sorted(actual - set(listed))} extra={sorted(set(listed) - actual)}"
        )


def check_sidecar(path: Path) -> None:
    sidecar = path.with_suffix(".sha256")
    expected = f"{digest(path)}  {path.name}\n"
    if sidecar.read_text(encoding="ascii") != expected:
        fail(f"companion checksum mismatch: {sidecar.relative_to(ROOT)}")


def load_group(path: Path) -> tuple[dict[str, str], list[list[str]]]:
    metadata: dict[str, str] = {}
    lines = path.read_text(encoding="ascii").splitlines()
    for index, line in enumerate(lines):
        fields = line.split("\t")
        if fields[0] == "columns":
            if fields[1:] != GROUP_COLUMNS:
                fail(f"unexpected columns: {path.relative_to(ROOT)}")
            return metadata, [row.split("\t") for row in lines[index + 1:] if row]
        if len(fields) != 2 or fields[0] in metadata:
            fail(f"malformed metadata: {path.relative_to(ROOT)} line {index + 1}")
        metadata[fields[0]] = fields[1]
    fail(f"missing columns row: {path.relative_to(ROOT)}")


def audit_campaign(target: int, group_count: int) -> dict[str, int | str]:
    target_low = 10 ** (target - 1)
    target_high = 10 ** target
    unit_total = 90 if target == 12 else 900
    totals = {"delta645": 0, "delta646": 0, "primes": 0, "anchors": 0}
    expected_id = 0

    for group in range(group_count):
        path = ROOT / f"results/n{target}/n{target}_g{group:02}.tsv"
        check_sidecar(path)
        metadata, rows = load_group(path)
        expected_metadata = {
            "schema": "A092645-A092646",
            "target_n": str(target),
            "group_id": str(group),
            "group_count": str(group_count),
            "unit_first": str(group * 90),
            "unit_count": "90",
            "unit_total": str(unit_total),
            "unit_width": "10000000000",
            "source_sha256": SOURCE_HASH,
            "binary_sha256": BINARY_HASH,
            "backend": "12.0",
            "compiler_family": "gcc",
            "compiler_version": "13.3.0",
            "openmp": "201511",
        }
        if metadata != expected_metadata or len(rows) != 90:
            fail(f"metadata or row-count mismatch: {path.relative_to(ROOT)}")

        elapsed_ns = 0
        for row in rows:
            if len(row) != 14 or row[3] != "COMPLETE" or row[13] != "COMPLETE":
                fail(f"malformed or incomplete row: {path.relative_to(ROOT)}")
            numeric = [int(row[i]) for i in (0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12)]
            unit_id, low, high, delta645, delta646, primes, anchors, first_valid, first_prime, last_valid, last_prime, elapsed = numeric
            expected_low = target_low + expected_id * 10**10
            if (
                unit_id != expected_id or low != expected_low or high != low + 10**10
                or primes != anchors + 5 or first_valid != 1 or last_valid != 1
                or first_prime >= low or last_prime < high or elapsed <= 0
            ):
                fail(f"unit invariant mismatch: target={target} unit={unit_id}")
            totals["delta645"] += delta645
            totals["delta646"] += delta646
            totals["primes"] += primes
            totals["anchors"] += anchors
            elapsed_ns += elapsed
            expected_id += 1

        RUN_TOTALS[(target, group)] = elapsed_ns

    if expected_id != unit_total or target_low + expected_id * 10**10 != target_high:
        fail(f"coverage mismatch: target={target}")

    aggregate_path = ROOT / f"results/n{target}/n{target}_all.tsv"
    check_sidecar(aggregate_path)
    aggregate = dict(
        line.split("\t")
        for line in aggregate_path.read_text(encoding="ascii").splitlines()
        if line
    )
    baseline645 = 58448789 if target == 12 else 538618333
    baseline646 = 58446494 if target == 12 else 538638118
    expected_aggregate: dict[str, str] = {
        "schema": "A092645-A092646-aggregate",
        "target_n": str(target),
        "low": str(target_low),
        "high": str(target_high),
        "unit_total": str(unit_total),
        "delta645": str(totals["delta645"]),
        "delta646": str(totals["delta646"]),
        "primes": str(totals["primes"]),
        "anchors": str(totals["anchors"]),
        "baseline645": str(baseline645),
        "baseline646": str(baseline646),
        "total645": str(baseline645 + totals["delta645"]),
        "total646": str(baseline646 + totals["delta646"]),
        "difference": str(abs((baseline645 + totals["delta645"]) - (baseline646 + totals["delta646"]))),
        "source_sha256": SOURCE_HASH,
        "binary_sha256": BINARY_HASH,
        "backend": "12.0",
        "complete": "YES",
    }
    if aggregate != expected_aggregate:
        fail(f"aggregate mismatch: target={target}")
    return {key: int(value) if value.isdigit() else value for key, value in aggregate.items()}


def load_terms() -> list[tuple[int, int, int, int, str, str]]:
    path = ROOT / "data/terms.tsv"
    raw = path.read_bytes()
    if not raw.endswith(b"\n\n") or raw.endswith(b"\n\n\n"):
        fail("terms.tsv must end in exactly one blank line")
    rows = []
    for line in raw.decode("ascii").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 6:
            fail("malformed terms.tsv row")
        rows.append((*(int(value) for value in fields[:4]), fields[4], fields[5]))
    if len(rows) != 13 or [row[0] for row in rows] != list(range(1, 14)):
        fail("terms.tsv index coverage mismatch")
    for row in rows:
        source = ("OEIS-prefix", "known") if row[0] <= 11 else (f"n{row[0]}-aggregate", "validated")
        if row[3] != abs(row[2] - row[1]) or row[4:] != source:
            fail(f"terms.tsv arithmetic or provenance mismatch at n={row[0]}")
    return rows


def check_bfiles(terms: list[tuple[int, int, int, int, str, str]]) -> None:
    for column, sequence in ((1, "092645"), (2, "092646"), (3, "092647")):
        path = ROOT / f"data/b{sequence}.txt"
        raw = path.read_bytes()
        if not raw.endswith(b"\n\n") or raw.endswith(b"\n\n\n"):
            fail(f"b{sequence}.txt must end in exactly one blank line")
        rows = []
        for line in raw.decode("ascii").splitlines():
            if line:
                fields = line.split(" ")
                if len(fields) != 2:
                    fail(f"malformed b{sequence}.txt row")
                rows.append((int(fields[0]), int(fields[1])))
        if rows != [(row[0], row[column]) for row in terms]:
            fail(f"b{sequence}.txt does not match terms.tsv")
        if len(raw) >= 10_000_000 or max(map(len, raw.splitlines())) >= 1000:
            fail(f"b{sequence}.txt exceeds OEIS size limits")


def check_runs() -> None:
    rows = [
        line.split("\t")
        for line in (ROOT / "validation/runs.tsv").read_text(encoding="ascii").splitlines()
        if line and not line.startswith("#")
    ]
    if len(rows) != 11:
        fail("runs.tsv row-count mismatch")
    for fields in rows:
        if len(fields) != 11:
            fail("malformed runs.tsv row")
        target, group, unit_first, unit_count, row_count = map(int, fields[:5])
        path = ROOT / fields[9]
        if (
            unit_first != group * 90 or unit_count != 90 or row_count != 90
            or fields[6:9] != ["unknown", "unknown", "unknown"]
            or not path.is_file() or fields[10] != digest(path)
            or Decimal(fields[5]) != Decimal(RUN_TOTALS[(target, group)]) / Decimal(10**9)
        ):
            fail(f"runs.tsv mismatch: target={target} group={group}")


def check_publication_state() -> None:
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    paper = ROOT / "paper/A092645-A092647.tex"
    pdf = ROOT / "paper/A092645-A092647.pdf"
    if (
        not paper.is_file()
        or not pdf.is_file()
        or list((ROOT / "paper").glob("*.tex")) != [paper]
        or list((ROOT / "paper").glob("*.pdf")) != [pdf]
    ):
        fail("final manuscript artifact mismatch")
    if not pdf.read_bytes().startswith(b"%PDF-"):
        fail("malformed manuscript PDF")
    if cff.count('doi: "10.5281/zenodo.22194072"') != 2:
        fail("CITATION.cff DOI mismatch")
    if cff.count('url: "https://doi.org/10.5281/zenodo.22194072"') != 2:
        fail("CITATION.cff DOI URL mismatch")
    if 'version: "v1.0.1"' not in cff or 'repository-code: "https://github.com/carcorti/A092645_646_647"' not in cff:
        fail("CITATION.cff version or repository mismatch")
    paper_text = paper.read_text(encoding="utf-8")
    required_publication_text = (
        "https://github.com/carcorti/A092645_646_647",
        "https://doi.org/10.5281/zenodo.22194072",
    )
    if any(value not in paper_text or value not in readme for value in required_publication_text):
        fail("README or manuscript publication metadata mismatch")
    forbidden_markers = (
        "zenodo." + ("x" * 8),
        "pre" + "publication " + "place" + "holder",
        "pro" + "visional " + "manu" + "script",
    )
    if any(marker in cff or marker in readme or marker in paper_text for marker in forbidden_markers):
        fail("stale pre-release marker found")
    forbidden = {"paper_review", "src_review", "oeis", "review_packet"}
    if any(part in forbidden for path in ROOT.rglob("*") for part in path.parts):
        fail("private review or editorial material found in package")


RUN_TOTALS: dict[tuple[int, int], int] = {}


def main() -> int:
    try:
        check_global_checksums()
        if digest(ROOT / "src/a092645_a092646.c") != SOURCE_HASH:
            fail("canonical source hash mismatch")
        aggregate12 = audit_campaign(12, 1)
        aggregate13 = audit_campaign(13, 10)
        if (ROOT / "results/n12/n12_all.tsv").read_bytes() != (ROOT / "results/n13/n12_all.tsv").read_bytes():
            fail("target-12 baseline copy mismatch")
        if (ROOT / "results/n12/n12_all.sha256").read_bytes() != (ROOT / "results/n13/n12_all.sha256").read_bytes():
            fail("target-12 baseline sidecar copy mismatch")
        terms = load_terms()
        check_bfiles(terms)
        if terms[11][1:4] != (aggregate12["total645"], aggregate12["total646"], aggregate12["difference"]):
            fail("target-12 terms do not match aggregate")
        if terms[12][1:4] != (aggregate13["total645"], aggregate13["total646"], aggregate13["difference"]):
            fail("target-13 terms do not match aggregate")
        check_runs()
        check_publication_state()
    except (KeyError, OSError, UnicodeError, ValueError) as error:
        print(f"PACKAGE AUDIT FAIL: {error}", file=sys.stderr)
        return 1
    print("PACKAGE AUDIT PASS: 990 units, 13 terms, 3 b-files, final-release metadata")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
