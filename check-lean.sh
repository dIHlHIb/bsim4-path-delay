#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ "${1:-}" = --replay ]; then
    python3 -B dcdata.py
    python3 -B clocks.py
fi
cd lean
export LEAN_NUM_THREADS=1
work=$(mktemp -d .check.XXXXXXXX)
export LEAN_PATH="$PWD/$work"
cleanup() {
    for file in "$work"/*.olean "$work/log"; do
        if [ -f "$file" ]; then unlink "$file"; fi
    done
    rmdir "$work"
}
trap cleanup EXIT
for mod in DCData Statement DC Passage Composition Records Main; do
    if ! lean -j1 -o "$work/$mod.olean" "$mod.lean" > "$work/log" 2>&1; then
        cat "$work/log"
        exit 1
    fi
    cat "$work/log"
    if grep -q 'sorry' "$work/log"; then exit 1; fi
done
grep -F "'Delay.eight_cases' depends on axioms: [propext, Classical.choice, Quot.sound]" "$work/log" >/dev/null
echo "PASS Lean"
