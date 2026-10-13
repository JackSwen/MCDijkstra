#!/usr/bin/env bash
# mmpbsa_withoutvmd.sh — per-pose three-body MMPBSA on the minimized last
# frames (no further minimization; all structures are used as-is).
#
# For each pose folder <id>/ (prepared by prepare.sh: lastframe.pdb plus
# per-chain P.psf/P.pdb and Q.psf/Q.pdb at the minimized geometry):
#   - pdb2pqr ONCE on the whole complex, then the pqr is split by chain ID
#     (col 22) for the three Delphi runs (complex / P / Q)
#   - NACCESS on the complex, P, and Q
#   - VDW complex : LAST ENERGY line of ../mc_out/<id>/out/1.log, field 8
#                   (from the existing 10000-step minimization)
#   - VDW chains  : NAMD single-point evaluation of P and Q at the minimized
#                   geometry (minimize 1 step; the step-0 ENERGY line is
#                   used, so the structure is NOT minimized further)
#   - x y z       : mass center of chain Q in lastframe.pdb (Angstrom)
#   binding_free_energy = complex_sum - P_sum - Q_sum
#     where each sum = coulombic + polar-solvation + vdw + non-polar-solvation
#
# Log: <script_dir>/mmpbsa.txt :
#   name  x  y  z  coulombic  polar-solvation  vdw  non-polar-solvation  binding_free_energy
#   (complex components + BFE, all energies in kcal/mol)
# Then <script_dir>/mmpbsa_class.txt per distance:
#   distance  cx  cy  cz  max_energy  min_energy  name_min_energy  name_max_energy
#   (cx cy cz = mass center of the min-energy pose of that distance)
#
# Usage: ./mmpbsa_withoutvmd.sh [--jobs N]
#   --jobs N   parallel poses (default 2 — Delphi85 peaks at ~5 GB RAM per pose)
#   Resume: poses already listed in mmpbsa.txt are skipped.

set -euo pipefail
shopt -s nullglob

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MC_OUT="$SCRIPT_DIR/../mc_out"
TOPPAR="$SCRIPT_DIR/../toppar"
LOG="${MMPBSA_LOG:-$SCRIPT_DIR/mmpbsa.txt}"

jobs=2
while [[ $# -gt 0 ]]; do
    case "$1" in
        --jobs) jobs="$2"; shift 2 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

# tool locations: override via environment, e.g.
#   NACCESS=/usr/local/bin/naccess PDB2PQR=/usr/local/bin/pdb2pqr.py \
#   DELPHI=/path/to/Delphi85 ./mmpbsa_withoutvmd.sh
NACCESS="${NACCESS:-$HOME/Documents/Naccess/naccess}"
PDB2PQR="${PDB2PQR:-$HOME/Documents/pdb2pqr/pdb2pqr.py}"
DELPHI="${DELPHI:-Delphi85}"
GAMMA="${GAMMA:-0.0054}"
BETA="${BETA:-0.92}"
KT2KCAL=0.592

for tool in "$NACCESS" "$PDB2PQR"; do
    [[ -x "$tool" ]] || { echo "ERROR: not found: $tool" >&2; exit 1; }
done
command -v "$DELPHI" >/dev/null || { echo "ERROR: not found: $DELPHI" >&2; exit 1; }
command -v namd2 >/dev/null || { echo "ERROR: not found: namd2" >&2; exit 1; }

[[ -f "$LOG" ]] || printf '%s %s %s %s %s %s %s %s %s\n' \
    name x y z coulombic polar-solvation vdw non-polar-solvation binding_free_energy > "$LOG"

delphi_run() {
    local pqr="$1" out="$2" param="$3" coul solv attempt
    cat > "$param" << EOF
scale=2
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
    local name="$1" d="$SCRIPT_DIR/$1" f
    if grep -q "^$name " "$LOG" 2>/dev/null; then
        echo "skip    $name (already in log)"
        return 0
    fi
    for f in lastframe.pdb P.psf P.pdb Q.psf Q.pdb; do
        if [[ ! -s "$d/$f" ]]; then
            echo "WARN    $name: missing $f (run prepare.sh first)" >&2
            return 0
        fi
    done
    [[ -f "$MC_OUT/$name/out/1.log" ]] || { echo "WARN    $name: missing ../mc_out/$name/out/1.log" >&2; return 0; }

    (
        cd "$d" || exit 1

        # ── mass center of chain Q (same masses as masscentpdb_pqr.sh) ──
        read -r x y z <<< "$(awk '$1=="ATOM" && substr($0,22,1)=="Q" {
            ATOM=substr($0,14,1);
            if(ATOM=="C") mn=12.0107; else if(ATOM=="N") mn=14.0067; else if(ATOM=="O") mn=15.9994; else if(ATOM=="S") mn=32.065; else mn=1.008;
            xn=substr($0,31,8)+0; yn=substr($0,39,8)+0; zn=substr($0,47,8)+0;
            mt+=mn; sx+=xn*mn; sy+=yn*mn; sz+=zn*mn
        } END { printf "%.4f %.4f %.4f", sx/mt, sy/mt, sz/mt }' lastframe.pdb)"
        [[ "$x" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no chain-Q atoms in lastframe.pdb" >&2; exit 1; }

        # ── VDW complex: LAST ENERGY line of the existing minimization ──
        vdw_c="$(grep '^ENERGY:' "$MC_OUT/$name/out/1.log" | tail -1 | awk '{print $8}')"
        [[ "$vdw_c" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no ENERGY line in out/1.log" >&2; exit 1; }

        # ── pdb2pqr ONCE on the complex, then split the pqr by chain ──
        grep '^ATOM' lastframe.pdb > 4delphi.pdb
        "$PDB2PQR" --ff=charmm --chain 4delphi.pdb 4delphi.pqr > pdb2pqr.log 2>&1 \
            || { echo "WARN    $name: pdb2pqr failed (see $d/pdb2pqr.log)" >&2; exit 1; }
        awk 'substr($0,22,1)=="P"' 4delphi.pqr > P.pqr
        awk 'substr($0,22,1)=="Q"' 4delphi.pqr > Q.pqr

        # ── Delphi for complex / P / Q ──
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

        # ── NACCESS for complex / P / Q ──
        "$NACCESS" 4delphi.pdb > /dev/null 2>&1 || { echo "WARN    $name: naccess failed (complex)" >&2; exit 1; }
        "$NACCESS" P.pdb > /dev/null 2>&1 || { echo "WARN    $name: naccess failed (P)" >&2; exit 1; }
        "$NACCESS" Q.pdb > /dev/null 2>&1 || { echo "WARN    $name: naccess failed (Q)" >&2; exit 1; }
        sasa_c="$(awk '/^TOTAL/ {print $2; exit}' 4delphi.rsa)"
        sasa_P="$(awk '/^TOTAL/ {print $2; exit}' P.rsa)"
        sasa_Q="$(awk '/^TOTAL/ {print $2; exit}' Q.rsa)"
        for v in "$sasa_c" "$sasa_P" "$sasa_Q"; do
            [[ "$v" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no TOTAL SASA in rsa files" >&2; exit 1; }
        done

        # ── VDW chains: NAMD single-point evaluation at the minimized
        #    geometry (minimize 1; the step-0 ENERGY line is used, so no
        #    further minimization is applied) ──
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
                || { echo "WARN    $name: namd2 failed for chain $ch (see $d/namd_${ch}.log)" >&2; exit 1; }
            eval "vdw_${ch}=\"\$(grep -m1 '^ENERGY:' namd_${ch}.log | awk '{print \$8}')\""
            eval "v=\$vdw_${ch}"
            [[ "$v" =~ ^-?[0-9.]+$ ]] || { echo "WARN    $name: no ENERGY line for chain $ch" >&2; exit 1; }
        done

        # ── assemble: kT -> kcal/mol, nonpolar, per-system sums, BFE ──
        read -r cc cp cv cn bfe <<< "$(awk \
            -v ccc="$coul_c" -v scc="$solv_c" -v vcc="$vdw_c" -v acc="$sasa_c" \
            -v ccP="$coul_P" -v scP="$solv_P" -v vcP="$vdw_P" -v acP="$sasa_P" \
            -v ccQ="$coul_Q" -v scQ="$solv_Q" -v vcQ="$vdw_Q" -v acQ="$sasa_Q" \
            -v k="$KT2KCAL" -v g="$GAMMA" -v b="$BETA" \
            'BEGIN {
                cc = ccc*k; cp = scc*k; cv = vcc; cn = g*acc+b;
                pc = ccP*k; pp = scP*k; pv = vcP; pn = g*acP+b;
                qc = ccQ*k; qp = scQ*k; qv = vcQ; qn = g*acQ+b;
                printf "%.4f %.4f %.4f %.4f %.4f", cc, cp, cv, cn, \
                    (cc+cp+cv+cn) - (pc+pp+pv+pn) - (qc+qp+qv+qn)
            }')"

        line="$name $x $y $z $cc $cp $cv $cn $bfe"
        printf '%s\n' "$line" >> "$LOG"
        echo "done    $name"
    ) || echo "FAILED  $name"
}

export -f run_one delphi_run
export SCRIPT_DIR MC_OUT TOPPAR PDB2PQR DELPHI NACCESS GAMMA BETA KT2KCAL LOG

folders=()
for d in "$SCRIPT_DIR"/*/; do
    [[ -f "$d/lastframe.pdb" ]] || continue
    folders+=("$(basename "$d")")
done
if [[ ${#folders[@]} -eq 0 ]]; then
    echo "ERROR: no pose folders with lastframe.pdb found (run prepare.sh first)" >&2
    exit 1
fi

echo "Pose folders: ${#folders[@]} (--jobs $jobs)"
echo "Log          : $LOG"
SECONDS=0
printf '%s\n' "${folders[@]}" | xargs -P "$jobs" -I{} bash -c 'run_one "$1"' _ {}

# keep the log sorted by name (header stays on top)
tmp="$(mktemp "$SCRIPT_DIR/.mmpbsa_sort.XXXXXX")"
{ head -1 "$LOG"; tail -n +2 "$LOG" | sort -V; } > "$tmp"
mv "$tmp" "$LOG"

# per-distance summary: cx cy cz = mass center of the min-energy pose
{
    printf 'distance cx cy cz max_energy min_energy name_min_energy name_max_energy\n'
    awk 'NR>1 {
        d=$1; sub(/_.*/,"",d); e=$NF
        if (!(d in seen) || e<min[d]) { min[d]=e; minN[d]=$1; minx[d]=$2; miny[d]=$3; minz[d]=$4 }
        if (!(d in seen) || e>max[d]) { max[d]=e; maxN[d]=$1 }
        seen[d]++
    }
    END {
        for (d in min) printf "%s %.4f %.4f %.4f %.4f %.4f %s %s\n", d, minx[d], miny[d], minz[d], max[d], min[d], minN[d], maxN[d]
    }' "$LOG" | sort -k1,1n
} > "$SCRIPT_DIR/mmpbsa_class.txt"

echo ""
echo "Done in $((SECONDS/60)) min $((SECONDS%60)) s: $(( $(wc -l < "$LOG") - 1 )) poses in $LOG"
echo "Per-distance summary: $SCRIPT_DIR/mmpbsa_class.txt"
