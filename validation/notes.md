# Validation notes

## Evidence classes

- Production self-tests: quick fixtures, exact known-term checks, partition
  invariance, manifest failure tests, CLI rejection tests, and the full replay
  through `n = 11`, all implemented in the frozen C17 source.
- Independent arithmetic and backend check: the original retained Python
  validator uses a bytearray Eratosthenes sieve and reproduces A092645 and
  A092646 through `n = 8` without libprimesieve.
- Independent backend and matcher check: the original retained PARI/GP 2.15.4
  validator uses `nextprime`, `precprime`, and a maximal-run state machine. It
  reproduces the complete first target-13 production unit.
- Shared-backend cross-mode check: a historical primesieve/mawk pilot matched
  the PARI pilot. This is recorded evidence, not a separate public validator.
- Report-only evidence: a historical reviewer-written NumPy check was not
  retained and is not acceptance-critical or described as rerunnable.

The exact public command is `validation/run.sh`. It checks dependencies, the
complete package checksum manifest, package structure and cross-file
arithmetic through `check_pkg.py`, campaign sidecars, source/build tests, both
frozen aggregates, the Python validator, and the PARI/GP validator, exiting
nonzero on the first mismatch.

## Production telemetry

Raw terminal logs were not preserved as authoritative publication artifacts.
The group manifests are the primary structured production records. Each row
contains its half-open interval, counts, boundary diagnostics, elapsed
nanoseconds, status, source identity, binary identity, compiler version, and
backend version. `runs.tsv` is a compact index derived from those frozen rows.

The summed per-unit elapsed fields are 438.151986168 seconds for the 90
target-12 units and 4801.220701176 seconds for the 900 target-13 units. Units
ran concurrently, so these are workload sums, not campaign wall times. No
authoritative whole-campaign wall time, CPU time, or peak RSS was retained;
those fields are explicitly `unknown` in `runs.tsv`.

Large generated prime streams were never required and are absent by design.
The manifests and checksum sidecars are sufficient to audit unit coverage and
to resume or reproduce the computation from the frozen source.

## Certification boundary

The Python check covers all published terms only through `n = 8`. The PARI/GP
check covers 1 of 900 target-13 units, namely
`[1000000000000, 1010000000000)`, and matched increments 5204163 and 5204101,
361840208 anchors, and the recorded halo/closure primes. Neither validator is
a full independent repetition of the target-12 or target-13 campaign.

## Canonical b-file source gate

The current computed sources are `results/n12/n12_all.tsv` and
`results/n13/n13_all.tsv`, both marked complete and backed by all expected
group manifests and checksum sidecars. The greatest validated contiguous
terminal index is 13. The workspace b-files and their public copies each have
13 consecutive rows, end at index 13, and are byte-identical pairwise. The
workspace files under `data/history/` end at index 11 and are classified only
as historical OEIS prefixes; they agree with the first 11 public rows and are
not copied into this package. No additional b-file exists below the public
tree.
