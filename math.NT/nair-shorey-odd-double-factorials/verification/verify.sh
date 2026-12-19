#!/bin/sh
# Run from any directory. All input paths are relative to this script.
set -eu
export LC_ALL=C
cd "$(dirname "$0")"
PYTHON=${PYTHON:-python3}
CXX=${CXX:-c++}
JOBS=${JOBS:-4}
case "$JOBS" in
    [1-9]|[12][0-9]|3[0-2]) ;;
    *) echo "JOBS must be an integer from 1 to 32" >&2; exit 2 ;;
esac
build=$(mktemp -d "${TMPDIR:-/tmp}/odd-df.XXXXXXXX")
trap 'rm -rf "$build"' EXIT
trap 'exit 1' HUP INT TERM

# Optional GMP_PREFIX selects a non-default installation directory.
if [ -z "${GMP_PREFIX:-}" ] && [ -f /opt/homebrew/include/gmpxx.h ]; then
    GMP_PREFIX=/opt/homebrew
fi
set --
if [ -n "${GMP_PREFIX:-}" ]; then
    set -- -isystem "$GMP_PREFIX/include" "-L$GMP_PREFIX/lib"
fi
# CXXFLAGS is intentionally expanded into separate compiler arguments.
"$CXX" -std=c++17 ${CXXFLAGS:--O3 -ftrapv} "$@" signs.cpp -lgmpxx -lgmp -o "$build/signs"

"$PYTHON" -B -u - <<'PY'
import runpy
import sys
if sys.version_info < (3, 10):
    raise SystemExit("Python 3.10 or newer is required")
for module in ("spectral", "cutoffs", "heights", "comparison", "dual", "blocks", "small"):
    if module != "spectral":
        print()
    print("[" + module + "]")
    runpy.run_module(module, run_name="__main__")
PY

printf '\n[middle]\n'
"$PYTHON" -B middle.py >"$build/rows" 2>"$build/bands" || { cat "$build/bands" >&2; exit 1; }
cat "$build/bands"
pids=""
j=0
while [ "$j" -lt "$JOBS" ]; do
    "$build/signs" "$j" "$JOBS" <"$build/rows" >"$build/result.$j" &
    pids="$pids $!"
    j=$((j+1))
done
failed=0
for pid in $pids; do wait "$pid" || failed=1; done
[ "$failed" -eq 0 ] || exit 1
"$PYTHON" -B - "$build" "$JOBS" <<'PY'
import sys
from pathlib import Path
from common import check
build, jobs = Path(sys.argv[1]), int(sys.argv[2])
rows = [list(map(int, (build/f"result.{j}").read_text().split())) for j in range(jobs)]
check(all(len(r) == 5 for r in rows))
n, d, retry, left, right = zip(*rows)
check(sum(n) == 13853)
print("Signed CRT leaves", sum(n), "max d", max(d), "retries", sum(retry))
print("Half sums", sum(left), "+", sum(right))
print("\nAll arithmetic checks passed.")
PY
