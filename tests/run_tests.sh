#!/bin/sh
# Checks of rnxz on the files in examples/. Usage: sh tests/run_tests.sh [path of the program]
# If rnx2crx (or RNX2CRX) is installed, the table also shows the size with Compact RINEX and gzip.

prog=${1:-./rnxz}
root=$(cd "$(dirname "$0")/.." && pwd)
case $prog in */*) prog=$(cd "$(dirname "$prog")" && pwd)/$(basename "$prog") ;; esac
ex=$root/examples
tmp=$(mktemp -d) || exit 1
trap 'rm -rf "$tmp"' EXIT
passed=0
failed=0

check() { # check "description" command...: the command must succeed
  what=$1
  shift
  if "$@" >/dev/null 2>&1; then passed=$((passed + 1)); else
    failed=$((failed + 1))
    echo "FAILED: $what"
  fi
}
refused() { # refused "description" command...: the program must stop with exit code 2 and write no file
  what=$1
  shift
  rm -f "$tmp/none"
  "$@" "$tmp/none" >/dev/null 2>&1
  if [ $? -eq 2 ] && [ ! -e "$tmp/none" ]; then passed=$((passed + 1)); else
    failed=$((failed + 1))
    echo "FAILED: $what"
  fi
}
roundtrip() { # roundtrip file: compress and restore at both levels, compare with the original
  for level in 1 2; do
    check "$(basename "$1"): compress, level $level" "$prog" c -$level "$1" "$tmp/$level.rnxz"
    check "$(basename "$1"): decompress, level $level" "$prog" d "$tmp/$level.rnxz" "$tmp/out"
    check "$(basename "$1"): restored file is identical, level $level" cmp "$1" "$tmp/out"
  done
}
size() { wc -c <"$1" | tr -d ' '; }

"$prog" --version || { echo "cannot run $prog"; exit 1; }
crx=$(command -v rnx2crx || command -v RNX2CRX)

echo
echo "File sizes in bytes"
printf '%-40s %10s %10s %10s %10s %10s\n' file RINEX gzip crx+gz 'rnxz -1' 'rnxz -2'
for f in "$ex"/*.rnx "$ex"/*.[0-9][0-9]o; do
  name=$(basename "$f")
  roundtrip "$f"
  # the stored file must open, and the program must write the same bytes on every computer
  ref=$ex/reference/${name%.rnx}.rnxz
  check "$name: reference file restores the original" sh -c '"$1" d "$2" "$3" && cmp "$3" "$4"' - "$prog" "$ref" "$tmp/out" "$f"
  check "$name: compressed file equals the reference file" cmp "$tmp/1.rnxz" "$ref"
  c=-
  if [ -n "$crx" ]; then c=$("$crx" - <"$f" 2>/dev/null | gzip -c | wc -c | tr -d ' '); fi
  printf '%-40s %10s %10s %10s %10s %10s\n' "$name" "$(size "$f")" "$(gzip -c "$f" | wc -c | tr -d ' ')" "$c" \
    "$(size "$tmp/1.rnxz")" "$(size "$tmp/2.rnxz")"
done
echo

# unusual but valid input: every byte must come back
s=$ex/zimm1000.98o
awk '{printf "%s\r\n", $0}' "$s" >"$tmp/crlf.98o"
roundtrip "$tmp/crlf.98o"
head -c 500001 "$s" >"$tmp/cut.98o"
roundtrip "$tmp/cut.98o"
awk 'NR % 500 == 0 {print "this line is not RINEX"; next} {print}' "$s" >"$tmp/foreign_lines.98o"
roundtrip "$tmp/foreign_lines.98o"

# standard input and output
"$prog" c - - <"$s" >"$tmp/pipe.rnxz"
"$prog" d - - <"$tmp/pipe.rnxz" >"$tmp/pipe.98o"
check "standard input and output" cmp "$s" "$tmp/pipe.98o"

# input that is not valid must be refused, and no file may be written
r=$ex/reference/zimm1000.98o.rnxz
n=$(size "$r")
{ head -c 60000 "$r"; printf 'damage'; tail -c +60007 "$r"; } >"$tmp/changed.rnxz"
head -c $((n - 1000)) "$r" >"$tmp/short.rnxz"
echo "plain text" >"$tmp/text"
refused "changed bytes are detected" "$prog" d "$tmp/changed.rnxz"
refused "missing end is detected" "$prog" d "$tmp/short.rnxz"
refused "input is not an rnxz file" "$prog" d "$tmp/text"
refused "input is not a RINEX file" "$prog" c "$tmp/text"

if [ $failed -eq 0 ]; then echo "All $passed checks passed."; else
  echo "$failed of $((passed + failed)) checks failed."
  exit 1
fi
