#!/usr/bin/env bash
# prepare.sh — extract the last (minimized) frame from every finished MD pose
# in ../mc_out and set up the per-pose folders for the MMPBSA test.
#
# For each pose folder ../mc_out/<id>/ with phos_<id>.psf and out/1.coor:
#   1. writes a small VMD tcl (lastframe_extract.tcl) that loads the psf and
#      the NAMD binary coordinate file and saves, at the minimized geometry:
#        ../mc_out/<id>/lastframe.pdb   (whole complex)
#        ../mc_out/<id>/P.psf P.pdb     (chain P alone)
#        ../mc_out/<id>/Q.psf Q.pdb     (chain Q alone)
#   2. creates <id>/ here and copies those five files into it
#
# Resume: poses whose folder here already has all five files are skipped.
#
# Usage: ./prepare.sh [--jobs N]    (run from mmpbsa_10000_minimization/)
#   --jobs N   parallel pose folders (default 4; VMD text mode is light)

set -euo pipefail
shopt -s nullglob

jobs=4
while [[ $# -gt 0 ]]; do
    case "$1" in
        --jobs) jobs="$2"; shift 2 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MC_OUT="$SCRIPT_DIR/../mc_out"

[[ -d "$MC_OUT" ]] || { echo "ERROR: no such folder: $MC_OUT" >&2; exit 1; }

run_one() {
    local id="$1" d="$MC_OUT/$1" f ready=1
    for f in lastframe.pdb P.psf P.pdb Q.psf Q.pdb; do
        [[ -s "$SCRIPT_DIR/$id/$f" ]] || ready=0
    done
    if [[ $ready -eq 1 ]]; then
        echo "skip    $id (files already copied)"
        return 0
    fi
    if [[ ! -f "$d/phos_${id}.psf" || ! -f "$d/out/1.coor" ]]; then
        echo "WARN    $id: missing phos_${id}.psf or out/1.coor" >&2
        return 0
    fi
    cat > "$d/lastframe_extract.tcl" << EOF
mol new phos_${id}.psf
mol addfile out/1.coor type namdbin waitfor all
set sel [atomselect top all frame last]
\$sel writepdb lastframe.pdb
set selP [atomselect top "segname P" frame last]
\$selP writepsf P.psf
\$selP writepdb P.pdb
set selQ [atomselect top "segname Q" frame last]
\$selQ writepsf Q.psf
\$selQ writepdb Q.pdb
quit
EOF
    ( cd "$d" && vmd -dispdev text -e lastframe_extract.tcl > lastframe_extract.log 2>&1 ) \
        || { echo "FAILED  $id: vmd failed (see $d/lastframe_extract.log)" >&2; return 0; }
    for f in lastframe.pdb P.psf P.pdb Q.psf Q.pdb; do
        [[ -s "$d/$f" ]] || { echo "FAILED  $id: $f not produced" >&2; return 0; }
    done
    mkdir -p "$SCRIPT_DIR/$id"
    for f in lastframe.pdb P.psf P.pdb Q.psf Q.pdb; do
        cp "$d/$f" "$SCRIPT_DIR/$id/$f"
    done
    echo "done    $id"
}
export -f run_one
export SCRIPT_DIR MC_OUT

folders=()
for d in "$MC_OUT"/*/; do
    folders+=("$(basename "$d")")
done
[[ ${#folders[@]} -eq 0 ]] && { echo "ERROR: no pose folders in $MC_OUT" >&2; exit 1; }

echo "Pose folders: ${#folders[@]} (--jobs $jobs)"
printf '%s\n' "${folders[@]}" | xargs -P "$jobs" -I{} bash -c 'run_one "$1"' _ {}
