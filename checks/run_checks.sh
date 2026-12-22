#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# File:    checks/run_checks.sh
# Paper:   Gauran, Park, Rattsev, Peterson, Kann, Park (2022). Ann. Appl. Stat.
#          16(3):1459-1475.
# Purpose: Build every table and figure with the default settings of its
#          script, compare each with the paper by code, and write the
#          comparison as Markdown.
# Usage:   bash checks/run_checks.sh [RESULTS.md]
#          Run from the repository root. Outputs go to results/ and figures/
#          (or under LOCALFDR_OUTPUT). The comparison is written to the file
#          given, checks/RESULTS.md by default. Exit status 1 if a check fails.
#          CORES sets the parallel processes of Table 3 (default 4).
#          Table 3 and Figure 1 are skipped when the protein domain files
#          (data/domains/, or LOCALFDR_DOMAINS) are not there.
# -----------------------------------------------------------------------------
set -euo pipefail
python=${PYTHON:-python3}  # a Python 3 interpreter (standard library only)
output=${LOCALFDR_OUTPUT:-$(pwd)}
report=${1:-checks/RESULTS.md}
domains=${LOCALFDR_DOMAINS:-data/domains}

# Whether the six protein domain files, which are not included in the
# repository, are there.
have_domains() {
  local d
  for d in cd00054 cd00083 cd00590 smart00179 smart00209 cd00063; do
    [ -f "$domains/$d.txt" ] || return 1
  done
}

for script in scripts/*.R; do
  if ! have_domains && grep -q 'data/domains' "$script"; then
    echo "skipped $script ($domains not found)"
    continue
  fi
  case $script in
    *table3*) Rscript "$script" --cores="${CORES:-4}" > /dev/null ;;
    *) Rscript "$script" > /dev/null ;;
  esac
done

status=0
"$python" checks/check_tables.py "$output/results" "$output/results/checks" || status=1
"$python" checks/check_figures.py archive/figures "$output/figures" "$output/results" \
  "$output/results/checks" || status=1
"$python" checks/write_results.py "$output/results/checks" > "$report"
exit $status
