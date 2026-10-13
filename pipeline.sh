#!/usr/bin/env bash
# pipeline.sh — for every accepted Monte Carlo pose (dimer PDB) in <dimer_dir>:
#   1. create a per-pose folder <out_dir>/<pose_name>/
#   2. run phos_MD.sh on the pose (phosphorylate + implicit MD minimize)
#   3. collect the minimized TOTAL energy
# then, per moving-distance package (the distance number in the pose name),
# report the minimal and maximal energy:
#   <out_dir>/energies.txt :  distance  min_energy  min_pose  max_energy  max_pose
#
# Usage: ./pipeline.sh <dimer_dir> [<out_dir>] [--jobs N]   (run from the repo root)
#   <dimer_dir>  input: the folder with the generated dimers (mc_pose output)
#   <out_dir>    output: created automatically if missing (default: <dimer_dir>/md)
#   --jobs N     parallel poses; cores per pose = all cores / N
#                automatically (override with NAMD_CORES=...), so
#                --jobs 32 uses 1 core per pose on a 32-core machine
#
# Resume: poses whose .energy file already exists are skipped.

set -euo pipefail
shopt -s nullglob

jobs=1
args=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --jobs) jobs="$2"; shift 2 ;;
        -*) echo "Unknown option: $1" >&2; exit 1 ;;
        *) args+=("$1"); shift ;;
    esac
done

if [[ ${#args[@]} -lt 1 || ${#args[@]} -gt 2 ]]; then
    echo "Usage: $0 <dimer_dir> [<out_dir>] [--jobs N]"
    echo "  e.g.  $0 mc_test"
    echo "        $0 mc_test results --jobs 4"
    exit 1
fi

mc_dir="${args[0]}"
out_root="${args[1]:-$mc_dir/md}"
phos_resid=699

# cores per pose: automatic = all cores divided by the number of jobs;
# override with NAMD_CORES=... if you want a different split
if [[ -n "${NAMD_CORES:-}" ]]; then
    cores_per_job="$NAMD_CORES"
else
    if command -v nproc >/dev/null 2>&1; then
        total_cores="$(nproc)"
    elif command -v sysctl >/dev/null 2>&1; then
        total_cores="$(sysctl -n hw.ncpu 2>/dev/null || echo 1)"   # macOS
    else
        total_cores=1
    fi
    cores_per_job=$(( total_cores / jobs ))
    [[ $cores_per_job -lt 1 ]] && cores_per_job=1
fi
export NAMD_CORES="$cores_per_job"

[[ -d "$mc_dir" ]] || { echo "ERROR: no such dimer folder: $mc_dir" >&2; exit 1; }

mkdir -p "$out_root"

# ---- collect accepted poses (skip the native dimer) ----
poses=()
for f in "$mc_dir"/*.pdb; do
    b="$(basename "$f")"
    [[ "$b" == "pose_0000_0000.pdb" ]] && continue
    poses+=("$f")
done
if [[ ${#poses[@]} -eq 0 ]]; then
    echo "ERROR: no dimer PDBs found in $mc_dir (run mc_pose first)" >&2
    exit 1
fi
echo "Poses to process: ${#poses[@]} (--jobs $jobs x $cores_per_job cores = $((jobs * cores_per_job)) cores)"
echo "Results go to    : $out_root/"

# ---- step 1-2: per-pose folder + phos_MD (parallel with xargs) ----
run_one() {
    local pose="$1" name md_dir energy_file out energy
    name="$(basename "$pose" .pdb)"
    md_dir="$out_root/$name"
    energy_file="$md_dir/$name.energy"

    if [[ -s "$energy_file" ]]; then
        echo "reuse   $name ($(cat "$energy_file"))"
        return 0
    fi

    echo "=== $name ==="
    out="$(./phos_MD.sh "$md_dir" "$pose" "$phos_resid" 2>&1)" || true
    energy="$(echo "$out" | grep -oE 'energy : -?[0-9.]+' | head -1 | awk '{print $3}')" || true
    if [[ -z "$energy" ]]; then
        echo "WARN: no energy for $name (phos_MD failed)"
        echo "FAILED" > "$energy_file"
    else
        echo "$energy" > "$energy_file"
        echo "energy  $name = $energy"
    fi
}
export -f run_one
export out_root phos_resid

printf '%s\n' "${poses[@]}" | xargs -P "$jobs" -I{} bash -c 'run_one "$1"' _ {}

# ---- step 3: per distance package, min and max energy (with their pose ids) ----
{
    for pose in "${poses[@]}"; do
        name="$(basename "$pose" .pdb)"
        dist="${name%%_*}"
        en="$(cat "$out_root/$name/$name.energy" 2>/dev/null || echo nan)"
        printf '%s\t%s\t%s\n' "$dist" "$en" "$name"
    done
} > "$out_root/all.tsv"

{
    printf 'distance\tmin_energy\tmin_pose\tmax_energy\tmax_pose\n'
    awk -F'\t' '$2 ~ /^-?[0-9.]+$/ {
        if (!($1 in min) || $2 < min[$1]) { min[$1] = $2; minP[$1] = $3 }
        if (!($1 in max) || $2 > max[$1]) { max[$1] = $2; maxP[$1] = $3 }
    }
    END {
        for (d in min) printf "%s\t%.4f\t%s\t%.4f\t%s\n", d, min[d], minP[d], max[d], maxP[d]
    }' "$out_root/all.tsv" | sort -t$'\t' -k1,1n
} > "$out_root/energies.txt"

echo ""
echo "=== energies per moving distance (min / max) ==="
cat "$out_root/energies.txt"
echo ""
echo "wrote $out_root/energies.txt"
