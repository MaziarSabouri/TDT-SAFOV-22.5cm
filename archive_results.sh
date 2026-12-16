#!/usr/bin/env bash
# Move every generated result of one geometry into Results_<DATE>_<geometry>/ (a dated snapshot).
#   bash archive_results.sh             DATE = date of the newest result file, geometry = $SAFOV_GEOMETRY (26cm)
#   bash archive_results.sh 2026-12-20
# Results are MOVED; the paper's figures/ and tables/ are COPIED (the LaTeX build keeps working).
# Code, the α calibration and the paper text are not touched.
set -e
cd "$(dirname "$(readlink -f "$0")")"
GEOM=${SAFOV_GEOMETRY:-22.5cm}
TAG=$( [ "$GEOM" = "22.5cm" ] && echo "" || echo "_$GEOM" )
PAPER=$( [ "$GEOM" = "22.5cm" ] && echo "TDT-SAFOV-PAPER" || echo "TDT-SAFOV-${GEOM}-PAPER" )
ITEMS=("results_SAFOV$TAG" "results_late_window_SAFOV$TAG" "cgn_results_SAFOV$TAG" "cgn_results_SAFOV${TAG}_noprior"
       "paper_analysis$TAG" "paper_analysis${TAG}_noprior")
COPY=("$PAPER/figures" "$PAPER/tables")
FILES=(run_*.log late_window*.log Results-SAFOV*.zip)
present=()
for x in "${ITEMS[@]}" "${FILES[@]}"; do [ -e "$x" ] && present+=("$x"); done
[ ${#present[@]} -eq 0 ] && { echo "nothing to archive for $GEOM"; exit 0; }
DATE=${1:-$(find "${present[@]}" -type f -printf '%TY-%Tm-%Td\n' | sort | tail -1)}
DEST="Results_${DATE}_${GEOM}"
for x in "${present[@]}"; do
  [ -e "$DEST/$x" ] && { echo "ERROR: $DEST/$x exists — not overwriting"; exit 1; }
done
for x in "${present[@]}"; do mkdir -p "$DEST/$(dirname "$x")"; mv "$x" "$DEST/$x"; echo "  $x → $DEST/$x"; done
for x in "${COPY[@]}"; do
  [ -d "$x" ] && [ -n "$(ls -A "$x")" ] && { mkdir -p "$DEST/$(dirname "$x")"; cp -r "$x" "$DEST/$x"; echo "  $x copied → $DEST/$x"; }
done
echo "archived ${#present[@]} item(s) in $DEST"
