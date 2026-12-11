#!/usr/bin/env bash
# run_MC.sh — two-stage Monte Carlo sampling of the dimer.
#   stage 1: the moving monomer's mass center is placed on spheres around the
#            fixed monomer (probing from 10 A up to the first clash-free
#            distance, then attempts distributed with the sphere area ratio:
#            n(d)/N = (d/D)^2)
#   stage 2: a fixed number of random rotations per accepted position
#   clashing poses are rejected.
#
# Usage: ./run_MC.sh <fix_pdb> <moving_pdb> <moving_attempts> <rotations>
#                    [--outdir DIR] [--dmin F] [--dmax F] [--probe N] [--seed N]
#   fix_pdb         fixed monomer (e.g. STAT5B_Y699_dimer_P.pdb)
#   moving_pdb      moving monomer (e.g. STAT5B_Y699_dimer_Q.pdb)
#   moving_attempts moving attempts N at the FIRST distance (d0); farther
#                   distances get N*(d/d0)^2 attempts (sphere area ratio)
#   rotations       fixed rotations tried per accepted position
#
# Output: <outdir>/ (default: mcposetest/)
#   <CCCC>_<RRRR>_<DD>.pdb   accepted poses (CCCC = mass-center cluster id,
#                            RRRR = rotation attempt, DD = distance in A)
#   pose_0000_0000.pdb       the native dimer
#   moves.tsv                comprehensive log of EVERY attempt (probing and
#                            Monte Carlo): pose_id, phase, cluster_id, rot,
#                            dist, direction, translation, rotation matrix,
#                            center, status
#   levels.txt               per-distance acceptance statistics
#   mc_points.pdb            one POT atom per accepted mass center (for the
#                            ChimeraX sampling-density figure; B-factor = dist)
#   success_ratio.txt        distance  attempts  accepted  success_ratio

set -euo pipefail

[[ $# -ge 4 ]] || { echo "Usage: $0 <fix_pdb> <moving_pdb> <moving_attempts> <rotations> [--outdir DIR] ..." >&2; exit 1; }

fix_pdb="$1"
moving_pdb="$2"
attempt="$3"
rots="$4"
shift 4

# project root: search upward for the Makefile, so this script works from
# script/ or from the project root alike
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
while [[ ! -f "$ROOT/Makefile" && "$ROOT" != "/" ]]; do ROOT="$(dirname "$ROOT")"; done
[[ -f "$ROOT/Makefile" ]] || { echo "ERROR: cannot locate the project root (Makefile)" >&2; exit 1; }

outdir=mcpose
dmin=10
dmax=80
probe=100
threads=1
seed=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --outdir) outdir="$2"; shift 2 ;;
        --dmin) dmin="$2"; shift 2 ;;
        --dmax) dmax="$2"; shift 2 ;;
        --probe) probe="$2"; shift 2 ;;
        --threads) threads="$2"; shift 2 ;;
        --seed) seed="$2"; shift 2 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

[[ -f "$fix_pdb" ]] || { echo "ERROR: not found: $fix_pdb" >&2; exit 1; }
[[ -f "$moving_pdb" ]] || { echo "ERROR: not found: $moving_pdb" >&2; exit 1; }
[[ "$attempt" =~ ^[0-9]+$ && "$rots" =~ ^[0-9]+$ ]] \
    || { echo "ERROR: moving_attempts and rotations must be positive integers" >&2; exit 1; }
[[ -x "$ROOT/bin/mc_pose" ]] || { echo "ERROR: bin/mc_pose not found — run 'make' first" >&2; exit 1; }

[[ "$outdir" = /* ]] || outdir="$ROOT/$outdir"
args=("$ROOT/bin/mc_pose" --fixed "$fix_pdb" --moving "$moving_pdb" --outdir "$outdir")
args+=(--attempt "$attempt" --rots "$rots" --dmin "$dmin" --dmax "$dmax" --probe "$probe" --threads "$threads")
[[ -n "$seed" ]] && args+=(--seed "$seed")

mkdir -p "$outdir"
echo "Running: ${args[*]}"
"${args[@]}"

# ── mass-center point cloud: one POT atom per accepted position ──
# (B-factor = distance in A, so ChimeraX can color by radius:
#   color byattribute bfactor)
awk -F'\t' '($2=="probe" || $2=="mc") && $24=="accepted" && !seen[$3]++ {
    printf "HETATM%5d  POT POT A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           C  \n", $3, $3, $21, $22, $23, $5
}' "$outdir/moves.tsv" > "$outdir/mc_points.pdb"

# ── per-distance success ratio ──
{
    printf 'distance\tattempts\taccepted\tsuccess_ratio\n'
    awk -F'\t' '$2=="mc" {att[$5]++; if ($24=="accepted") acc[$5]++}
        END {for (d in att) printf "%d\t%d\t%d\t%.4f\n", d, att[d], acc[d], (att[d] ? acc[d]/att[d] : 0)}' \
        "$outdir/moves.tsv" | sort -n
} > "$outdir/success_ratio.txt"

echo "Done."
echo "  accepted poses    : $outdir/"
echo "  mass-center points: $outdir/mc_points.pdb   (POT atoms, B-factor = distance)"
echo "  success ratios    : $outdir/success_ratio.txt"
