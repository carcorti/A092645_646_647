#!/bin/sh
set -eu

root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)

cleanup() {
    make -C "$root/src" clean >/dev/null 2>&1 || true
}
trap cleanup EXIT HUP INT TERM

for tool in make gcc-13 pkg-config sha256sum python3 gp; do
    command -v "$tool" >/dev/null 2>&1 || {
        printf '%s\n' "error: required tool not found: $tool" >&2
        exit 1
    }
done

test "$(pkg-config --modversion primesieve)" = "12.0" || {
    printf '%s\n' 'error: libprimesieve 12.0 is required' >&2
    exit 1
}

python3 -c 'import sys; raise SystemExit(sys.version_info < (3, 9))'

make -C "$root/src" clean
(cd "$root" && sha256sum -c SHA256SUMS)
python3 "$root/validation/check_pkg.py"

(cd "$root/results/n12" &&
    sha256sum -c n12_all.sha256 n12_g00.sha256)
(cd "$root/results/n13" &&
    sha256sum -c n12_all.sha256 n13_all.sha256 \
        n13_g00.sha256 n13_g01.sha256 n13_g02.sha256 \
        n13_g03.sha256 n13_g04.sha256 n13_g05.sha256 \
        n13_g06.sha256 n13_g07.sha256 n13_g08.sha256 \
        n13_g09.sha256)

make -C "$root/src" test
make -C "$root/src" test-full
make -C "$root/src" independent-check
"$root/src/a092645_a092646" verify 12 "$root/results/n12"
"$root/src/a092645_a092646" verify 13 "$root/results/n13"
gp -q -f "$root/validation/a092645_a092646_pari_check.gp"

printf '%s\n' 'PUBLIC VALIDATION: PASS'
