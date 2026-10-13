#!/usr/bin/env bash
# phos_MD.sh — phosphorylate one PDB at the target residue and minimize it in
# implicit solvent, all inside a per-pose directory <dir>/:
#   1. VMD  (phosphorylate.tcl)   -> <dir>/phos_<name>.psf + .pdb
#   2. sed  (implicit_min.config) -> <dir>/run_implicitMD.config
#   3. namd2 (GBIS minimization)  -> <dir>/out/ (output prefix <dir>/out/1)
#
# Usage: ./phos_MD.sh <dir> <input_pdb> <resid> [donor_pdb]   (run from the repo root)
#   e.g.  ./phos_MD.sh 1 STAT5B_Y699_dimer_P.pdb 699
#   If the input TYR has no phosphate atoms, the phosphate is grafted from
#   <donor_pdb>; when omitted, the matching pY file in THIS folder is used
#   automatically (STAT5B_pY699_dimer_<chain>.pdb).
# Cleanup for one pose: rm -rf <dir>

set -euo pipefail

if [[ $# -lt 3 || $# -gt 4 ]]; then
    echo "Usage: $0 <dir> <input_pdb> <resid> [donor_pdb]"
    echo "  e.g.  $0 1 STAT5B_Y699_dimer_P.pdb 699"
    exit 1
fi

rundir="$1"
input_pdb="$2"
phos_resid="$3"

# optional donor for phosphate grafting; default: the matching pY file
# in this folder (STAT5B_pY699_dimer_<chain>.pdb), falling back to the
# chain-P donor (any donor chain works - the graft fits ring by ring)
donor_pdb=""
if [[ $# -eq 4 ]]; then
    donor_pdb="$4"
else
    chain="${input_pdb%.pdb}"
    chain="${chain##*_}"
    candidate="$PWD/STAT5B_pY699_dimer_${chain}.pdb"
    [[ -f "$candidate" ]] || candidate="$PWD/STAT5B_pY699_dimer_P.pdb"
    [[ -f "$candidate" ]] && donor_pdb="$candidate"
fi

cores="${NAMD_CORES:-4}"   # per-pose cores; override with NAMD_CORES env,
                           # e.g. NAMD_CORES=2 ./pipeline.sh ... --jobs 16
min_steps=10000  # ~19 min/pose at 4 cores; within ~30 kcal/mol of 50000 steps

# absolute paths (NAMD resolves relative paths against the config's location)
abs_input="$input_pdb"
[[ "$input_pdb" = /* ]] || abs_input="$PWD/$input_pdb"
abs_rundir="$PWD/$rundir"
abs_donor=""
if [[ -n "$donor_pdb" ]]; then
    abs_donor="$donor_pdb"
    [[ "$donor_pdb" = /* ]] || abs_donor="$PWD/$donor_pdb"
fi

mkdir -p "$rundir"

# ---- step 1: phosphorylate (VMD) -> <dir>/phos_<name>.psf + .pdb ----
# copy the script into the pose folder and run VMD from there, so the pose
# folder is self-contained; phosphorylate.tcl then finds toppar/ one level up
echo "=== Step 1: phosphorylate $input_pdb at resid $phos_resid -> $rundir/ ==="
cp script/phosphorylate.tcl "$rundir/"
vmd_args=(-args "$abs_input" "$phos_resid")
[[ -n "$abs_donor" ]] && vmd_args+=("$abs_donor")
( cd "$rundir" && VMDNORLWRAP=1 vmd -dispdev text -e phosphorylate.tcl "${vmd_args[@]}" )

base="phos_$(basename "$input_pdb" .pdb)"
psf="$rundir/$base.psf"
pdb="$rundir/$base.pdb"
if [[ ! -s "$psf" || ! -s "$pdb" ]]; then
    echo "FAILED: $psf / $pdb were not created (is the input phosphorylated?)" >&2
    exit 1
fi

# ---- step 2: generate the concrete NAMD config from the template ----
# (NAMD resolves relative paths against the config file's own folder, so
#  PSF/PDB/OUT are relative to <dir>/; TOPPAR is absolute so it works no
#  matter how deeply <dir> is nested)
echo "=== Step 2: generate $rundir/run_implicitMD.config (minimize $min_steps steps) ==="
mkdir -p "$rundir/out"
sed -e "s|__PSF__|$base.psf|g" \
    -e "s|__PDB__|$base.pdb|g" \
    -e "s|__OUT__|out/1|g" \
    -e "s|__TOPPAR__|$PWD/toppar|g" \
    -e "s|__MINSTEPS__|$min_steps|g" \
    script/implicit_min.config > "$rundir/run_implicitMD.config"

# ---- step 3: NAMD GBIS minimization (namd2: 3.0.2 GBIS is broken) ----
echo "=== Step 3: namd2 minimization (+p$cores) ==="
namd2 +p"$cores" "$rundir/run_implicitMD.config" > "$rundir/out/1.log"

# ---- step 4: report the final TOTAL energy (last ENERGY line, field 12) ----
energy="$(grep '^ENERGY:' "$rundir/out/1.log" | tail -1 | awk '{print $12}')"

echo ""
echo "SUCCESS"
echo "  dir    : $rundir/"
echo "  system : $psf / $pdb"
echo "  energy : $energy kcal/mol (final TOTAL, $min_steps minimization steps)"
