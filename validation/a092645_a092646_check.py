#!/usr/bin/env python3
"""Independent bounded validator for OEIS A092645 and A092646.

This validation-only program uses Python's bytearray Eratosthenes sieve and a
deque-like six-residue window.  It does not call libprimesieve and is not a
production campaign backend.  Its fixed domain is n=1..8.
"""

from pathlib import Path
import sys


MAX_N = 8
TARGET = 10**MAX_N
# The first prime at or above 10^8 is 100000007.  The explicit margin lets the
# checker observe the closure prime instead of assuming a boundary result.
SIEVE_STOP = TARGET + 1000
EXPECTED_645 = [0, 0, 2, 10, 124, 1047, 8756, 78845]
EXPECTED_646 = [0, 0, 1, 15, 111, 1013, 8963, 78496]


def load_bfile(path: Path) -> list[int]:
    rows: list[int] = []
    for raw in path.read_text(encoding="ascii").splitlines():
        if not raw:
            continue
        fields = raw.split(" ")
        if len(fields) != 2:
            raise ValueError(f"malformed b-file row in {path}: {raw!r}")
        index, value = (int(field) for field in fields)
        if index != len(rows) + 1 or value < 0:
            raise ValueError(f"invalid b-file row in {path}: {raw!r}")
        rows.append(value)
    return rows


def odd_sieve(stop: int) -> bytearray:
    sieve = bytearray(b"\x01") * ((stop + 1) // 2)
    sieve[0] = 0
    p = 3
    while p * p < stop:
        if sieve[p // 2]:
            start = (p * p) // 2
            count = ((len(sieve) - 1 - start) // p) + 1
            sieve[start::p] = b"\x00" * count
        p += 2
    return sieve


def validate() -> tuple[list[int], list[int]]:
    cutoffs = [10**n for n in range(1, MAX_N + 1)]
    count645 = [0] * MAX_N
    count646 = [0] * MAX_N
    window: list[tuple[int, int]] = []
    closure_seen = False
    sieve = odd_sieve(SIEVE_STOP)

    def consume(prime: int) -> None:
        nonlocal closure_seen
        window.append((prime, prime & 3))
        if len(window) > 6:
            del window[0]
        if len(window) != 6:
            return
        anchor = window[4][0]
        residues = tuple(item[1] for item in window)
        if prime >= TARGET:
            closure_seen = True
        if residues == (3, 1, 1, 1, 1, 3):
            for i, cutoff in enumerate(cutoffs):
                if anchor < cutoff:
                    count645[i] += 1
        elif residues == (1, 3, 3, 3, 3, 1):
            for i, cutoff in enumerate(cutoffs):
                if anchor < cutoff:
                    count646[i] += 1

    consume(2)
    for number in range(3, SIEVE_STOP, 2):
        if sieve[number // 2]:
            consume(number)
            if closure_seen:
                break
    if not closure_seen:
        raise RuntimeError("closure prime was not observed")
    return count645, count646


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    b645 = load_bfile(root / "data" / "b092645.txt")
    b646 = load_bfile(root / "data" / "b092646.txt")
    actual645, actual646 = validate()
    if (
        b645[:MAX_N] != EXPECTED_645
        or b646[:MAX_N] != EXPECTED_646
        or actual645 != EXPECTED_645
        or actual646 != EXPECTED_646
    ):
        print(
            f"INDEPENDENT CHECK FAIL: {actual645=} {actual646=}",
            file=sys.stderr,
        )
        return 1
    print(
        "INDEPENDENT CHECK PASS:"
        f" n=1..{MAX_N} A092645={actual645} A092646={actual646}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
