#!/usr/bin/env bash
# mmpbsa_analysis.sh — cluster mmpbsa.txt by the Q mass center instead of the
# distance. Poses whose mass centers are within 1 A of each other form one
# cluster (the Monte Carlo scheme moves Q by mass center first, then rotates
# Q around that center, so many poses share nearly the same x, y, z).
#
# Input : <script_dir>/mmpbsa.txt (written by mmpbsa_withoutvmd.sh)
# Output: <script_dir>/mmpbsa_cluster.txt :
#   ID  cx  cy  cz  min_energy  max_energy  name_of_min_energy  name_of_max_energy
#   (ID = 1,2,3,... per data row; cx cy cz = cluster-average mass center;
#    energies = binding_free_energy)
#
# Usage: ./mmpbsa_analysis.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT="$SCRIPT_DIR/mmpbsa.txt"
OUT="$SCRIPT_DIR/mmpbsa_cluster.txt"

[[ -f "$INPUT" ]] || { echo "ERROR: no such file: $INPUT" >&2; exit 1; }

{
    printf 'ID cx cy cz min_energy max_energy name_of_min_energy name_of_max_energy\n'
    awk '
    function find(x) {
        if (parent[x] != x) parent[x] = find(parent[x])
        return parent[x]
    }
    NR > 1 {
        n++
        name[n] = $1; x[n] = $2; y[n] = $3; z[n] = $4; e[n] = $NF
        parent[n] = n; size[n] = 1
    }
    END {
        # single-linkage union of all pairs closer than 1 A
        for (i = 1; i <= n; i++)
            for (j = i + 1; j <= n; j++) {
                dx = x[i] - x[j]; if (dx > 1 || dx < -1) continue
                dy = y[i] - y[j]; if (dy > 1 || dy < -1) continue
                dz = z[i] - z[j]; if (dz > 1 || dz < -1) continue
                if (dx*dx + dy*dy + dz*dz < 1.0) {
                    ri = find(i); rj = find(j)
                    if (ri != rj) {
                        if (size[ri] < size[rj]) { parent[ri] = rj; size[rj] += size[ri] }
                        else                     { parent[rj] = ri; size[ri] += size[rj] }
                    }
                }
            }
        # per-cluster aggregates
        for (i = 1; i <= n; i++) {
            r = find(i)
            if (!(r in cnt)) {
                minE[r] = e[i]; maxE[r] = e[i]
                minN[r] = name[i]; maxN[r] = name[i]
                sx[r] = x[i]; sy[r] = y[i]; sz[r] = z[i]
            } else {
                if (e[i] < minE[r]) { minE[r] = e[i]; minN[r] = name[i] }
                if (e[i] > maxE[r]) { maxE[r] = e[i]; maxN[r] = name[i] }
                sx[r] += x[i]; sy[r] += y[i]; sz[r] += z[i]
            }
            cnt[r]++
        }
        m = 0
        for (r in cnt) {
            m++
            cx[r] = sx[r] / cnt[r]; cy[r] = sy[r] / cnt[r]; cz[r] = sz[r] / cnt[r]
            ord[m] = r
            dist[r] = cx[r]*cx[r] + cy[r]*cy[r] + cz[r]*cz[r]
        }
        # order clusters by distance from the origin (P)
        for (i = 1; i <= m; i++)
            for (j = i + 1; j <= m; j++)
                if (dist[ord[j]] < dist[ord[i]]) { t = ord[i]; ord[i] = ord[j]; ord[j] = t }
        for (i = 1; i <= m; i++) {
            r = ord[i]
            printf "%d %.4f %.4f %.4f %.4f %.4f %s %s\n", \
                i, cx[r], cy[r], cz[r], minE[r], maxE[r], minN[r], maxN[r]
        }
    }' "$INPUT"
} > "$OUT"

echo "clusters: $(($(wc -l < "$OUT") - 1))"
echo "wrote $OUT"
