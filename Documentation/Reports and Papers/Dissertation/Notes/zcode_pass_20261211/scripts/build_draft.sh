#!/bin/bash
# Build the ZCode draft: pdflatex, bibtex (run inside the build folder), then pdflatex again until no rerun is requested.
#   bash build_draft.sh <build folder name> [max extra passes]
D="/d/GitHub/Bipedal_Robot/Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203"
B="${1:-build_1}"
MAXP="${2:-5}"
cd "$D" || exit 1
mkdir -p "$B"
DW="D:/GitHub/Bipedal_Robot/Documentation/Reports and Papers/Dissertation/Draft_ZCode_20261203"
echo "START $(date)" > "$B/build_status.txt"
p=1
last=1
while [ "$p" -le "$MAXP" ]; do
  pdflatex -interaction=nonstopmode -file-line-error -output-directory="$B" main.tex > "$B/pass$p.log" 2>&1
  rc=$?
  last=$p
  echo "pass $p exit $rc" >> "$B/build_status.txt"
  if [ "$p" = "1" ]; then
    (cd "$B" && BIBINPUTS="$DW;" BSTINPUTS="$DW;" bibtex main > bibtex.log 2>&1)
    echo "bibtex exit $?" >> "$B/build_status.txt"
  elif ! grep -q -E "Rerun to get cross-references right|Label\(s\) may have changed" "$B/pass$p.log"; then
    break
  fi
  p=$((p+1))
done
echo "END $(date)" >> "$B/build_status.txt"
echo "passes run: $last" >> "$B/build_status.txt"
echo "error lines in last pass: $(grep -c '^!' "$B/pass$last.log")" >> "$B/build_status.txt"
grep -n -A4 '^!' "$B/pass$last.log" | head -40 >> "$B/build_status.txt"
echo "undefined in last pass: $(grep -c -i 'undefined' "$B/pass$last.log")" >> "$B/build_status.txt"
grep -i "undefined" "$B/pass$last.log" | head -10 >> "$B/build_status.txt"
echo "overfull hbox in last pass: $(grep -c 'Overfull' "$B/pass$last.log")" >> "$B/build_status.txt"
grep "Output written" "$B/pass$last.log" | tail -1 >> "$B/build_status.txt"
grep -i -E "error|warning|couldn't" "$B/bibtex.log" | grep -v "major issue" | head -5 >> "$B/build_status.txt"
echo BUILD_DONE
