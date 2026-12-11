#!/usr/bin/env bash
# run_minimization.sh — for every accepted pose PDB in the MC output folder:
#   1. phosphorylate Y699 via VMD (script/phosphorylate.tcl; phosphate placed
#      with the built-in CHARMM-GUI geometry — no donor needed)
#   2. generate run_implicitMD.config from config/implicit_min.config
#   3. namd2 GBIS minimization, 1000 steps (out/1.log + out/1.coor, which IS
#      the minimized last frame; a 1-frame dcd is written as well)
#   4. three-body MMPBSA on the minimized pose (right away, pose by pose):
#      VMD extracts lastframe.pdb + per-chain P/Q psf/pdb in the working folder,
#      then pdb2pqr once (pqr split per chain), Delphi85 x3, NACCESS x3,
#      complex VDW = last ENERGY line of out/1.log, chain VDW = single-point
#      NAMD evaluation (no further minimization)
#      -> mmpbsa_out/mmpbsa.txt (only this and mmpbsa_cluster.txt are kept)
#
# Usage: ./run_minimization.sh [--mc-dir DIR] [--outdir DIR] [--jobs N]
#   --mc-dir DIR   MC pose folder from run_MC.sh (default: mcpose/)
#   --outdir DIR   working folder (default: temp_MD/)
#   --jobs N       parallel poses; cores per pose = all cores / N
#                  (override with NAMD_CORES=...)
#   DONOR_PDB=/path/to/donor.pdb (optional): graft the phosphate from a
#                  specific phosphorylated structure instead of the built-in
#                  CHARMM-GUI geometry
#   Resume: a pose whose minimization completed (out/1.coor + out/1.log with
#   the last ENERGY step >= min_steps + the .done/.energy marker) is skipped,
#   as is a pose already listed in mmpbsa.txt; anything unfinished is redone.

set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# project root: search upward for the Makefile, so this script works from
# script/ or from the project root alike
ROOT="$SCRIPT_DIR"
while [[ ! -f "$ROOT/Makefile" && "$ROOT" != "/" ]]; do ROOT="$(dirname "$ROOT")"; done
[[ -f "$ROOT/Makefile" ]] || { echo "ERROR: cannot locate the project root (Makefile)" >&2; exit 1; }

mc_dir="$ROOT/mcpose_2"
out_root="$ROOT/temp_MD"
jobs=1
while [[ $# -gt 0 ]]; do
    case "$1" in
        --mc-dir) mc_dir="$2"; shift 2 ;;
        --outdir) out_root="$2"; shift 2 ;;
        --jobs) jobs="$2"; shift 2 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

phos_resid=699
min_steps=1000

NACCESS=~/Documents/Naccess/naccess
PDB2PQR="$ROOT/pdb2pqr/pdb2pqr.py"
DELPHI=Delphi85
DELPHI_SCALE=1.5        # grids per A: 2 = finest/standard, 1.5 = fast, 1 = coarse
TOPPAR="$ROOT/toppar"
OUT="$ROOT/mmpbsa_out"
LOG="$OUT/mmpbsa.txt"
GAMMA=0.0054
BETA=0.92
KT2KCAL=0.592

if [[ -n "${NAMD_CORES:-}" ]]; then
    cores_per_job="$NAMD_CORES"
else
    cores_per_job=$(( $(nproc) / jobs ))
    [[ $cores_per_job -lt 1 ]] && cores_per_job=1
fi
export NAMD_CORES="$cores_per_job"

for tool in "$NACCESS" "$PDB2PQR"; do
    [[ -x "$tool" ]] || { echo "ERROR: not found: $tool (adjust NACCESS/PDB2PQR in this script)" >&2; exit 1; }
done
command -v "$DELPHI" >/dev/null || { echo "ERROR: not found: $DELPHI" >&2; exit 1; }
command -v vmd >/dev/null || { echo "ERROR: not found: vmd" >&2; exit 1; }
command -v namd2 >/dev/null || { echo "ERROR: not found: namd2" >&2; exit 1; }

[[ -d "$mc_dir" ]] || { echo "ERROR: no such MC pose folder: $mc_dir (run run_MC.sh first)" >&2; exit 1; }
[[ -d "$TOPPAR" ]] || { echo "ERROR: no toppar/ in $ROOT" >&2; exit 1; }

donor=""
if [[ -n "${DONOR_PDB:-}" ]]; then
    donor="$DONOR_PDB"
else
    candidate="$ROOT/STAT5B_pY699_dimer_P.pdb"
    [[ -f "$candidate" ]] && donor="$candidate"
fi
[[ -z "$donor" || -f "$donor" ]] || { echo "ERROR: donor not found: $donor" >&2; exit 1; }

mkdir -p "$out_root" "$OUT"
[[ -f "$LOG" ]] || printf '%s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s %s\n' \
    name x y z complex_free_energy Q_free_energy P_free_energy binding_free_energy \
    Q_coulombic Q_polar-solvation Q_vdw Q_non-polar-solvation \
    P_coulombic P_polar-solvation P_vdw P_non-polar-solvation \
    complex_coulombic complex_polar-solvation complex_vdw complex_non-polar-solvation > "$LOG"

delphi_run() {
    local pqr="$1" out="$2" param="$3" attempt
    cat > "$param" << EOF
scale=$DELPHI_SCALE
perfil=70.0
in(modpdb4,file="$pqr",format = pqr)
indi=2.0
exdi=80.0
prbrad=1.4
salt=0.2
bndcon=2
maxc=0.001
linit=8000
energy(s,c,g)
EOF
    for attempt in 1 2; do
        if "$DELPHI" "$param" > "$out" 2>&1; then return 0; fi
        echo "WARN    Delphi attempt $attempt failed for $pqr, retrying" >&2
    done
    echo "WARN    Delphi failed for $pqr (see $out)" >&2
    return 1
}

run_one() {
    local pose="$1" name d f step vdw_c x y z
    name="$(basename "$pose" .pdb)"
    d="$out_root/$name"

    # pose already scored: its folders are cleaned up after success, so this
    # check MUST come first (otherwise deleted folders would re-trigger the
    # minimization)
    if grep -q "^$name " "$LOG" 2>/dev/null; then
        echo "reuse   $name (mmpbsa already in log)"
        return 0
    fi

    # ── stage A: minimization (redo unless provably complete) ──
    if [[ -s "$d/out/1.coor" && -s "$d/out/1.log" && ( -s "$d/$name.done" || -s "$d/$name.energy" ) ]]; then
        step="$(grep '^ENERGY:' "$d/out/1.log" | tail -1 | awk '{print $2}')"
        if [[ "$step" =~ ^[0-9]+$ && "$step" -ge "$min_steps" ]]; then
            echo "reuse   $name (minimization completed: $step steps)"
        else
            echo "resume  $name (minimization unfinished — redoing)"
            d=""
        fi
    else
        d=""
    fi

    if [[ -z "$d" ]]; then
        mkdir -p "$out_root/$name/out"
        d="$out_root/$name"
        cp "$ROOT/script/phosphorylate.tcl" "$d/"

        # 1. phosphorylate (VMD)
        vmd_args=(-args "$pose" "$phos_resid")
        [[ -n "$donor" ]] && vmd_args+=("$donor")
        ( cd "$d" && VMDNORLWRAP=1 vmd -dispdev text -e phosphorylate.tcl "${vmd_args[@]}" > phosphorylate.log 2>&1 ) \
            || { echo "FAILED  $name: phosphorylate failed (see $d/phosphorylate.log)"; return 0; }
        if [[ ! -s "$d/phos_${name}.psf" || ! -s "$d/phos_${name}.pdb" ]]; then
            echo "FAILED  $name: phos_${name}.psf/.pdb not created — last lines of phosphorylate.log:"
            tail -5 "$d/phosphorylate.log" >&2
            return 0
        fi

        # 2. concrete NAMD config from the template (TOPPAR absolute)
        sed -e "s|__PSF__|phos_${name}.psf|g" \
            -e "s|__PDB__|phos_${name}.pdb|g" \
            -e "s|__OUT__|out/1|g" \
            -e "s|__TOPPAR__|$TOPPAR|g" \
            -e "s|__MINSTEPS__|$min_steps|g" \
            "$ROOT/config/implicit_min.config" > "$d/run_implicitMD.config"

        # 3. NAMD GBIS minimization (namd2: CPU-only — namd3 offloads GBIS to
        #    the GPU and crashes with "Low global CUDA exclusion count")
        namd2 +p"$cores_per_job" "$d/run_implicitMD.config" > "$d/out/1.log" 2>&1 \
            || { echo "FAILED  $name: namd2 failed (see $d/out/1.log)"; return 0; }
        [[ -s "$d/out/1.coor" ]] || { echo "FAILED  $name: no out/1.coor written"; return 0; }

        # mark the pose complete (the MMPBSA part reads out/1.log + out/1.coor;
        # no TOTAL-energy file is needed)
        touch "$d/$name.done"
        echo "done    $name (minimized)"
    fi

    # ── stage B: three-body MMPBSA on the minimized pose (in the same
    #    temp_MD/<pose>/ working folder) ──
    if (
        cd "$d" || exit 1

        # extract the minimized last frame + per-chain psf/pdb (out/1.coor IS
        # the last frame; the dcd holds the same frame as well)
        cat > extract.tcl << EOF
mol new phos_${name}.psf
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
        vmd -dispdev text -e extract.tcl > extract.log 2>&1 \
            || { echo "WARN    $name: vmd extraction failed (see $d/extract.log)" >&2; exit 1; }
        for f in lastframe.pdb P.psf P.pdb Q.psf Q.pdb; do
            [[ -s "$f" ]] || { echo "WARN    $name: $f not produced" >&2; exit 1; }
        done

        # Q mass center (same masses as masscentpdb_pqr.sh)
        read -r x y z <<< "$(awk '$1=="ATOM" && substr($0,22,1)=="Q" {
            ATOM=substr($0,14,1);
            if(ATOM=="C") mn=12.0107; else if(ATOM=="N") mn=14.0067; else if(ATOM=="O") mn=15.9994; else if(ATOM=="S") mn=32.065; else mn=1.008;
            xn=substr($0,31,8)+0; yn=substr($0,39,8)+0; zn=substr($0,47,8)+0;
            mt+=mn; sx+=xn*mn; sy+=yn*mn; sz+=zn*mn
        } END { printf "%.4f %.4f %.4f", sx/mt, sy/mt, sz/mt }' lastframe.pdb)"
        [[ "$x" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no chain-Q atoms in lastframe.pdb" >&2; exit 1; }

        # complex VDW: LAST ENERGY line of the minimization
        vdw_c="$(grep '^ENERGY:' out/1.log | tail -1 | awk '{print $8}')"
        [[ "$vdw_c" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no ENERGY line in out/1.log" >&2; exit 1; }

        # pdb2pqr ONCE on the complex, then split the pqr by chain ID
        grep '^ATOM' lastframe.pdb > 4delphi.pdb
        "$PDB2PQR" --ff=charmm --chain 4delphi.pdb 4delphi.pqr > pdb2pqr.log 2>&1 \
            || { echo "WARN    $name: pdb2pqr failed (see $d/pdb2pqr.log)" >&2; exit 1; }
        awk 'substr($0,22,1)=="P"' 4delphi.pqr > P.pqr
        awk 'substr($0,22,1)=="Q"' 4delphi.pqr > Q.pqr

        # Delphi for complex / P / Q
        delphi_run 4delphi.pqr out_delphi.txt param_complex.txt || exit 1
        delphi_run P.pqr out_P.txt param_P.txt || exit 1
        delphi_run Q.pqr out_Q.txt param_Q.txt || exit 1

        coul_c="$(grep 'Coulombic' out_delphi.txt | tail -1 | awk '{print $(NF-1)}')"
        solv_c="$(grep 'Corrected reaction field energy' out_delphi.txt | tail -1 | awk '{print $(NF-1)}')"
        coul_P="$(grep 'Coulombic' out_P.txt | tail -1 | awk '{print $(NF-1)}')"
        solv_P="$(grep 'Corrected reaction field energy' out_P.txt | tail -1 | awk '{print $(NF-1)}')"
        coul_Q="$(grep 'Coulombic' out_Q.txt | tail -1 | awk '{print $(NF-1)}')"
        solv_Q="$(grep 'Corrected reaction field energy' out_Q.txt | tail -1 | awk '{print $(NF-1)}')"
        for v in "$coul_c" "$solv_c" "$coul_P" "$solv_P" "$coul_Q" "$solv_Q"; do
            [[ "$v" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: missing Coulombic/reaction-field in Delphi outputs" >&2; exit 1; }
        done

        # NACCESS for complex / P / Q
        "$NACCESS" 4delphi.pdb > /dev/null 2>&1 || { echo "WARN    $name: naccess failed (complex)" >&2; exit 1; }
        "$NACCESS" P.pdb > /dev/null 2>&1 || { echo "WARN    $name: naccess failed (P)" >&2; exit 1; }
        "$NACCESS" Q.pdb > /dev/null 2>&1 || { echo "WARN    $name: naccess failed (Q)" >&2; exit 1; }
        sasa_c="$(awk '/^TOTAL/ {print $2; exit}' 4delphi.rsa)"
        sasa_P="$(awk '/^TOTAL/ {print $2; exit}' P.rsa)"
        sasa_Q="$(awk '/^TOTAL/ {print $2; exit}' Q.rsa)"
        for v in "$sasa_c" "$sasa_P" "$sasa_Q"; do
            [[ "$v" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no TOTAL SASA in rsa files" >&2; exit 1; }
        done

        # chain VDW: NAMD single-point evaluation at the minimized geometry
        # (minimize 1; the step-0 ENERGY line is used, so the structure is
        # NOT minimized further). Cutoffs match config/implicit_min.config.
        for ch in P Q; do
            cat > "namd_${ch}.conf" << EOF
structure          ${ch}.psf
coordinates        ${ch}.pdb

paraTypeCharmm     on
parameters         $TOPPAR/par_all36m_prot.prm
parameters         $TOPPAR/toppar_water_ions_namd.str
parameters         $TOPPAR/par_all36_na.prm
parameters         $TOPPAR/par_all36_carb.prm
parameters         $TOPPAR/par_all36_lipid.prm
parameters         $TOPPAR/par_all36_cgenff.prm
parameters         $TOPPAR/stream/prot/toppar_all36_prot_na_combined.str

exclude            scaled1-4
1-4scaling         1.0
cutoff             12.
switching          on
switchdist         10.
pairlistdist       13.5

timestep           1.0
rigidBonds         all
nonbondedFreq      1
fullElectFrequency 1
stepspercycle      1

outputname         namd_${ch}
outputEnergies     10
temperature        310.15

minimize           1
EOF
            namd2 +p1 "namd_${ch}.conf" > "namd_${ch}.log" 2>&1 \
                || { echo "WARN    $name: namd2 failed for chain $ch" >&2; exit 1; }
            eval "vdw_${ch}=\"\$(grep -m1 '^ENERGY:' namd_${ch}.log | awk '{print \$8}')\""
            eval "v=\$vdw_${ch}"
            [[ "$v" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no ENERGY line for chain $ch" >&2; exit 1; }
        done

        # assemble: kT -> kcal/mol, nonpolar, per-system sums and components
        read -r csum qsum psum bfe qc qp qv qn pc pp pv pn cc cp cv cn <<< "$(awk \
            -v ccc="$coul_c" -v scc="$solv_c" -v vcc="$vdw_c" -v acc="$sasa_c" \
            -v ccP="$coul_P" -v scP="$solv_P" -v vcP="$vdw_P" -v acP="$sasa_P" \
            -v ccQ="$coul_Q" -v scQ="$solv_Q" -v vcQ="$vdw_Q" -v acQ="$sasa_Q" \
            -v k="$KT2KCAL" -v g="$GAMMA" -v b="$BETA" \
            'BEGIN {
                cc = ccc*k; cp = scc*k; cv = vcc; cn = g*acc+b;
                pc = ccP*k; pp = scP*k; pv = vcP; pn = g*acP+b;
                qc = ccQ*k; qp = scQ*k; qv = vcQ; qn = g*acQ+b;
                csum = cc+cp+cv+cn; psum = pc+pp+pv+pn; qsum = qc+qp+qv+qn;
                printf "%.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f", \
                    csum, qsum, psum, csum-psum-qsum, qc, qp, qv, qn, pc, pp, pv, pn, cc, cp, cv, cn
            }')"

        printf '%s\n' "$name $x $y $z $csum $qsum $psum $bfe $qc $qp $qv $qn $pc $pp $pv $pn $cc $cp $cv $cn" >> "$LOG"
        echo "mmpbsa  $name"
    ); then
        # success: the row is in the log — the working folder is no longer
        # needed (mmpbsa.txt + the final mmpbsa_cluster.txt suffice)
        rm -rf "$d"
    else
        echo "FAILED  $name (mmpbsa)"
    fi
}
export -f run_one delphi_run
export SCRIPT_DIR ROOT out_root phos_resid min_steps donor cores_per_job
export NACCESS PDB2PQR DELPHI DELPHI_SCALE TOPPAR OUT LOG GAMMA BETA KT2KCAL

poses=()
for f in "$mc_dir"/*.pdb; do
    [[ "${f##*/}" == "pose_0000_0000.pdb" ]] && continue
    poses+=("$f")
done
[[ ${#poses[@]} -eq 0 ]] && { echo "ERROR: no pose PDBs in $mc_dir" >&2; exit 1; }

echo "Poses to process: ${#poses[@]} (--jobs $jobs x $cores_per_job cores)"
printf '%s\n' "${poses[@]}" | xargs -P "$jobs" -I{} bash -c 'run_one "$1"' _ {}

# keep the log sorted by name (header stays on top)
tmp="$(mktemp "$OUT/.mmpbsa_sort.XXXXXX")"
{ head -1 "$LOG"; tail -n +2 "$LOG" | sort -V; } > "$tmp"
mv "$tmp" "$LOG"

echo ""
echo "mmpbsa log   : $LOG"
echo "When the whole run is finished, cluster the mass centers with:"
echo "  $ROOT/script/mmpbsa_analysis.sh $LOG $OUT/mmpbsa_cluster.txt $OUT/mc_points.pdb"
