# A092645-A092647

This repository supports the computation described in the accompanying
manuscript. OEIS A092645 and A092646 count maximal runs of exactly four
consecutive odd primes congruent to 1 and 3 modulo 4, respectively. A092647 is
the absolute difference of those counts.

Using the anchor convention (the fourth prime of the run is below `10^n`), the
exhaustive campaigns add these terms:

| n | A092645 | A092646 | A092647 |
|---:|---:|---:|---:|
| 12 | 538618333 | 538638118 | 19785 |
| 13 | 4993256372 | 4993304254 | 47882 |

## Contents

- `src/`: frozen C17 source and canonical Makefile.
- `data/`: complete OEIS b-files through `n = 13` and a consolidated term table.
- `results/n12/`: target-12 aggregate, group manifest, and SHA-256 sidecars.
- `results/n13/`: target-13 aggregate, ten group manifests, the required
  target-12 baseline copy, and all SHA-256 sidecars.
- `validation/`: public validation runner, package audit, independent
  validators, structured run telemetry, notes, and summary.
- `paper/A092645-A092647_v3.tex`: provisional manuscript source. No PDF is
  included.
- `CITATION.cff`: citation metadata with the draft Zenodo DOI placeholder.
- `LICENSE`: MIT license matching the established repository model.
- `SHA256SUMS`: complete checksum manifest for the publication tree, excluding
  the manifest itself.

New descriptive basenames are deliberately short (`terms.tsv`, `runs.tsv`,
`notes.md`, `summary.md`, and `run.sh`). Longer scientific basenames are
retained only where they are frozen identities or exact dependencies of the
reviewed build and validation workflow.

Review packets, external review reports, OEIS editorial material, generated
prime streams, and raw terminal logs are intentionally outside this package.
The complete unit manifests preserve ranges, counts, boundary diagnostics,
elapsed-unit telemetry, program identities, and checksums.

## Requirements

- Linux on an x86-64 CPU compatible with the Makefile's `znver4` target;
- GCC 13, GNU Make, pkg-config, and libprimesieve 12.x for the build; the
  frozen artifacts and complete public runner require exactly primesieve 12.0;
- Python 3.9 or later for the bounded independent check;
- PARI/GP 2.15.4 for the independent target-13 unit check;
- `sha256sum`.

The production environment used GCC 13.3.0, primesieve 12.0, and 16 OpenMP
threads.

## Build and test

From the repository root:

```sh
make -C src
make -C src test
make -C src test-full
make -C src independent-check
```

The complete public validation suite is fail-closed and includes the retained
PARI/GP computation, which took about 11 minutes on the original host:

```sh
validation/run.sh
```

## Reproduce the campaigns

The following commands start fresh resumable campaign directories. The
target-13 directory must contain the verified target-12 aggregate and its
sidecar before target 13 is authorized.

```sh
mkdir -p run/n12 run/n13
OMP_NUM_THREADS=16 src/a092645_a092646 next 12 run/n12
src/a092645_a092646 verify 12 run/n12
cp run/n12/n12_all.tsv run/n12/n12_all.sha256 run/n13/
for pass in 1 2 3 4 5 6 7 8 9 10; do
    OMP_NUM_THREADS=16 src/a092645_a092646 next 13 run/n13
done
src/a092645_a092646 verify 13 run/n13
```

Each uninterrupted `next 13` invocation completes one of the ten operational
groups; after an interruption, invoke `next` again until `status` reports
`groups 10 10`. Extra invocations after completion only repeat finalization.
`next` is restartable. The read-only `status` command reports progress, while
`verify` checks checksums, complete contiguous coverage, endpoints, identities,
and aggregate arithmetic. The frozen result manifests were produced by the
binary identity recorded within them; verification of those exact manifests
also checks that identity. The executable's statement that target 13 is not
self-authorizing is its frozen pre-campaign operational safeguard, not a
qualification of the completed and validated target-13 artifacts published
here.

## Data formats

Each b-file has two space-separated columns, `n a(n)`, no header, consecutive
indices, and one final blank line. `data/terms.tsv` records all three sequences,
the source classification, and certification status.

Each group manifest begins with key-value metadata followed by the columns
`unit_id`, `low`, `high`, `status`, `delta645`, `delta646`, `primes`, `anchors`,
`first_valid`, `first_prime`, `last_valid`, `last_prime`, `elapsed_ns`, and
`stop_reason`. The aggregate files record the campaign range, unit count,
increments, baselines, totals, difference, software identities, and completion
status.

## Validation boundary

The retained Python validator independently reproduces both primary sequences
through `n = 8` with an elementary sieve. The retained PARI/GP validator uses
a different prime backend and run-length state machine to reproduce one
complete target-13 production unit. The manuscript also records an unarchived
historical independent check of one complete target-12 production unit. No
independent implementation repeats all 990 new-range units. The exhaustive
claim rests on the reviewed production kernel, fixed ownership rule, complete
manifests, checksum verification, and fail-closed aggregation.

## Citation

Citation metadata are provided in `CITATION.cff`. The Zenodo DOI is currently
the deliberate prepublication placeholder `10.5281/zenodo.xxxxxxxx` and must
be replaced only after GitHub-Zenodo synchronization has assigned and verified
the official DOI.

The accompanying provisional manuscript source is
`paper/A092645-A092647_v3.tex`.

## License

This repository is distributed under the MIT License; see `LICENSE`.

The Zenodo DOI in this raw package is deliberately a placeholder. It must be
replaced everywhere only after the synchronized archive has assigned and
verified the official DOI.
