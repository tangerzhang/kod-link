#!/usr/bin/env bash
# End-to-end test of the k-mer linkage switch-error detector (``kod link``) on
# synthetic assemblies with injected switches: read support comes from the true
# haplotypes and the breakpoints are read off the chimeric contigs.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"
KOD=(python3 -m kod)

make
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
status=0

run_case () {
    # name, expected recall, ploidy, then generator options
    local name=$1 expect=$2 ploidy=$3
    shift 3
    local dir="$WORK/$name"
    echo ">> $name"
    python3 tests/make_switch_data.py --outdir "$dir" --ploidy "$ploidy" "$@" | sed 's/^/    /'
    local haps
    haps=$(seq -s, 1 "$ploidy" | sed -E 's/([0-9]+)/h\1/g')
    "${KOD[@]}" link --assembly "$dir/switch.asm.fa.gz" \
        --reads "$dir/switch.reads.fq.gz" \
        --haplotypes "$haps" --k 21 --threads 4 \
        --outdir "$dir/run" --force > "$dir/kod.log" 2>&1 \
        || { tail -20 "$dir/kod.log"; return 1; }
    python3 tests/check_link.py --truth "$dir/truth.tsv" \
        --events "$dir/run/05_link/k21/kod.link.events.tsv" --tol 1000 \
        --expect-recall "$expect" | sed 's/^/    /' || return 1
}

run_case diploid 1.0 2 || status=1
run_case triploid 1.0 3 --read-len 20000 --read-sd 5000 || status=1
run_case tetraploid 1.0 4 --error-rate 0.02 || status=1
run_case low_power 0.5 4 --coverage 5 --error-rate 0.02 || status=1
run_case no_switch 1.0 2 --switches 0 || status=1

echo ">> linkage self-test finished with status $status"
exit $status
