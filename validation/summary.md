# Validation summary

Date: 2026-08-31

Scope: release package for A092645, A092646, and derived A092647
through `n = 13` under the anchor cutoff convention.

## Commands

```sh
make -C src clean
make -C src test
make -C src test-full
make -C src independent-check
python3 validation/check_pkg.py
src/a092645_a092646 verify 12 results/n12
src/a092645_a092646 verify 13 results/n13
validation/run.sh
```

The production commands are documented in the root README. Structured
production telemetry is indexed by `validation/runs.tsv`; authoritative
whole-campaign wall time, CPU time, and peak RSS were not retained.

## Numerical result

| n | Units | Delta A092645 | Delta A092646 | A092645 | A092646 | A092647 |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 90 | 480169544 | 480191624 | 538618333 | 538638118 | 19785 |
| 13 | 900 | 4454638039 | 4454666136 | 4993256372 | 4993304254 | 47882 |

The last consolidated term row is
`13 4993256372 4993304254 47882`. All three b-files contain 13 consecutive
rows and match `data/terms.tsv` exactly in their respective value columns.

## Public validators

| Validator | Status | Dependency | Scope |
|---|---|---|---|
| `check_pkg.py` | PASS | Python 3.9 or later | package checksums, 990-unit coverage, aggregates, b-files, terms, telemetry, final-release metadata |
| C17 self-tests and verifier | PASS | GCC 13.3.0, primesieve 12.0 | known terms, fixtures, partitions, artifacts, complete frozen aggregates |
| `a092645_a092646_check.py` | PASS | Python 3.9 or later | independent sieve and matcher, `n = 1..8` |
| `a092645_a092646_pari_check.gp` | PASS | PARI/GP 2.15.4 | independent backend and matcher, first target-13 unit |

The validators are original retained artifacts, not reconstructions. The
historical NumPy check is report-only and not part of the public runner.

All 14 packaged campaign sidecar files passed; they protect 13 distinct
artifacts because the target-12 aggregate and sidecar are retained
byte-for-byte in both result directories. GCC and Clang quick builds, Address
Sanitizer, and UndefinedBehaviorSanitizer also passed. The public runner's
missing-tool failure path returned nonzero as intended. ThreadSanitizer was
not rerun because its known target-host runtime incompatibility is already
documented in the manuscript and it is not an acceptance gate for this
package.

The PARI/GP result was:

```text
INDEPENDENT N13 CHECK PASS range=1000000000000 1010000000000
blocks=20 anchors=361840208 primes=361840213
delta645=5204163 delta646=5204101
first_prime=999999999937 last_prime=1010000000011
```

## Checksums

| File | SHA-256 |
|---|---|
| `src/a092645_a092646.c` | `68d9a89319af2b017c409fe6abef89600805f586a2226db74472a24ab7a0a1e9` |
| `src/Makefile` | `8d40c04dc29cf4d68fc8c27abeb464e106dcac9adec3f5b3fe13672cec1f1cb0` |
| `data/b092645.txt` | `95524264489d9ff1332c447ff78576092aa4ac04251d7a8e7ea3ca0145c2a74d` |
| `data/b092646.txt` | `d707bbe26b835071f5087eb3436fe7730fe7075d1b1329d6b74a6ccebec9584a` |
| `data/b092647.txt` | `08bec14ca3821d4d7373b7dc23898baf60f154a64cc02b2c5f4113f2687fa310` |
| `data/terms.tsv` | `87e643afe102457508567c81854553b7422e287d188ad8db2b251628b994f255` |
| `results/n12/n12_all.tsv` | `7a66d5ec4fd973e4e692be11ec9e1dadf165e18413a3d790e16c28f65b1c3358` |
| `results/n13/n13_all.tsv` | `79e34cad06e03435ab08dac3ec0a15b96444c042d2412c26ad1a30d37e5560ae` |
| `validation/a092645_a092646_check.py` | `fb2403873c92d9b7c86f993e10f58b76b0a7c13fa4754cde05279ed8dd8df1cc` |
| `validation/a092645_a092646_pari_check.gp` | `30df05eac4fe7e16036120313cf51e506a1e63fbfe7e87bc6ecd224e53733ef6` |
| `validation/check_pkg.py` | `2d7e0c04082eaf6c12fbef9f88d8edf1830e399edfa0a3879d12bad5bfa23b17` |
| `validation/runs.tsv` | `e79f467e4e8d3014ff6588a564bdca294918a40f3c03bc820b694f85ec2faba1` |
| `paper/A092645-A092647.tex` | `7687591c7f5b1310362e310f4febb90505327e9286dd315d4cc485fbdda8d506` |
| `paper/A092645-A092647.pdf` | `5cd12b9780d8430401b7113f01684b8d6e59f08c19b133a95022aa42e4bc261d` |
| `CITATION.cff` | `5410e581daf369d4fe0c2067e8ca65f209b8a13343061558e2bd5515f7201271` |

The companion `SHA256SUMS` file covers the complete publication tree, except
for the checksum manifest itself, after this summary was frozen.
