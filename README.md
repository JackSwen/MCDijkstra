# MCDijkstra — Monte Carlo dimer sampling, MMPBSA scoring, and Dijkstra pathway search

Pipeline for the STAT5B dimer: two-stage Monte Carlo sampling of the mobile
monomer, phosphorylation + 1000-step GBIS minimization of every accepted
pose, three-body MMPBSA binding free energies (computed per pose right after
its minimization), grouping by the mass-center cluster ID carried in the
pose names, and a smoothest-pathway search (Dijkstra) over the positions.

## Layout

```
MCDijkstra/
├── run_MC.sh                  step 1: Monte Carlo sampling
├── run_minimization.sh        step 2: phosphorylation + 1000-step minimization
│                              + per-pose three-body MMPBSA (temp_MD/ workspace)
├── bin/                       compiled programs (make)
├── config/
│   └── implicit_min.config    NAMD GBIS minimization template (sed-filled)
├── script/                    supporting scripts (also usable from here)
└── src/                       C++ sources
```

## Before you start

1. **Tools**: VMD, NAMD2, pdb2pqr (bundled in pdb2pqr/), NACCESS,
   Delphi85, g++.
   Tool paths are set at the top of `run_minimization.sh` (`NACCESS`,
   `PDB2PQR`, `DELPHI`) — adjust if they differ from `~/Documents/...`.
2. **toppar/**: copy the CHARMM36 topology/parameter tree into
   `MCDijkstra/toppar/` (needs `par_all36m_prot.prm`,
   `toppar_water_ions_namd.str`, `par_all36_{na,carb,lipid,cgenff}.prm`,
   `stream/prot/toppar_all36_prot_na_combined.str`).
3. **Input PDBs** at the project root:
   - `STAT5B_Y699_dimer_P.pdb` — fixed monomer
   - `STAT5B_Y699_dimer_Q.pdb` — mobile monomer
   - no donor needed: the phosphate is placed with the built-in
     CHARMM-GUI geometry (`DONOR_PDB=...` optionally grafts from a
     specific phosphorylated structure instead)
4. **Build**:
   ```bash
   make
   ```

## Step 1 — Monte Carlo sampling

```bash
./run_MC.sh STAT5B_Y699_dimer_P.pdb STAT5B_Y699_dimer_Q.pdb 10000 100
#           fix_pdb                moving_pdb           attempts rotations
```

- **Probing**: starting at 10 Å, 100 attempts per distance in 2-Å steps;
  all fail → try 12, 14, … until the first clash-free distance **d0**.
- **Mass-center MC**: `attempts` moving attempts at d0; farther distances
  (2-Å shells) get more attempts following the **sphere area ratio**
  n(d) = N·(d/d0)².
- **Rotations**: the fixed `rotations` count of random Euler-angle
  rotations at every accepted position.
- Poses with inter-chain atom clashes (< 4 Å, `CLASH_MIN_DIST` in
  `src/mc_pose.cpp`) are rejected.
- `--threads N` parallelizes the MC phase with OpenMP (each position is an
  independent task; near-linear up to ~8 threads, then disk-bound).

Outputs in `mcpose/` (override with `--outdir`):
- `<cluster>_<rot>_<dist>.pdb` — accepted poses (cluster = mass-center
  cluster id, rot = rotation attempt, dist = distance in Å)
- `pose_0000_0000.pdb` — the native dimer
- `moves.tsv` — comprehensive log of EVERY attempt (phases: native /
  probe / mc) with direction, translation, rotation matrix, center, status
- `levels.txt` — per-distance acceptance statistics
- `mc_points.pdb` — one POT atom per accepted mass center (ChimeraX
  sampling-density figure; B-factor = distance)
- `success_ratio.txt` — distance, attempts, accepted, success_ratio

Options: `--outdir DIR --dmin F --dmax F --probe N --threads N --seed N`.
Note: with 10000 attempts the pose count reaches hundreds of thousands —
pick `attempts` so that step 2 stays feasible (see below).

## Step 2 — Minimization + per-pose MMPBSA + clustering

```bash
./run_minimization.sh --jobs 8
```

For every pose PDB in `mcpose/` (override with `--mc-dir`), one worker
works inside `temp_MD/<pose>/`:
1. phosphorylates Y699 via VMD (`script/phosphorylate.tcl`; phosphate
   placed with the built-in CHARMM-GUI geometry — no donor needed)
2. generates `run_implicitMD.config` from `config/implicit_min.config`
3. runs namd2 GBIS minimization, 1000 steps
   (`out/1.log`, `out/1.coor` = the minimized last frame, 1-frame dcd)
4. **immediately** runs the three-body MMPBSA on that minimized pose:
   VMD extracts `lastframe.pdb` + per-chain P/Q psf/pdb; pdb2pqr once on
   the complex (pqr split per chain); Delphi85 ×3 (complex/P/Q, grid
   `DELPHI_SCALE`); NACCESS ×3; complex VDW = last ENERGY line of
   `out/1.log`; chain VDW = single-point NAMD evaluation (no further
   minimization)
   → `mmpbsa_out/mmpbsa.txt`:
   `name x y z complex_free_energy Q_free_energy P_free_energy binding_free_energy`
   followed by the four components of Q, P and the complex
   (`*_coulombic *_polar-solvation *_vdw *_non-polar-solvation`), with
   `binding_free_energy = complex_sum − P_sum − Q_sum`
   then the working folder is deleted (only the log is kept).
5. **after the whole run is finished**, group by the mass-center cluster
   ID carried in the pose names (no re-clustering):

   ```bash
   script/mmpbsa_analysis.sh mmpbsa_out/mmpbsa.txt mmpbsa_out/mmpbsa_cluster.txt mmpbsa_out/mc_points.pdb
   ```

- `--jobs N`: parallel poses; cores per pose = all cores / N (override
  with `NAMD_CORES=...`). NAMD2 is used (CPU-only; namd3 < 3.0.3 crashes
  on GBIS with the GPU, and even namd3 3.0.3+ is not faster here).
- **Resume**: re-running the same command is always safe. A pose already
  listed in `mmpbsa.txt` is skipped entirely; a pose whose minimization
  completed (out/1.coor + out/1.log with the last ENERGY step >= min_steps
  + the `.done` marker) but is missing from the log skips to the MMPBSA
  stage; anything unfinished (crashed or interrupted) is redone from
  phosphorylation.
- **Cleanup**: after a pose's row is appended to `mmpbsa.txt`, its
  `temp_MD/<pose>/` folder is deleted — only `mmpbsa.txt` (and the final
  `mmpbsa_cluster.txt`) are kept. Note: the minimized structures are
  therefore not kept; the pathway's `path.pdb` visualization (mc_path)
  needs the lastframe pdbs, so keep structures if you plan to render the
  pathway models.

Scale check: measured ~5.7 min per 8-pose wave at jobs 8 (1000 steps +
Delphi scale 1.5) → ~77 poses/h. With 10000 MC attempts (~470k poses)
step 2 takes ~8.5 months at jobs 8 (roughly half at jobs 16) — reduce the
MC `attempts` (e.g. 200 → ~10k poses ≈ 5.5 days) to keep the run
feasible.

## Step 3 — Pathway search (Dijkstra, method 2.1.2)

```bash
# add the initial and final states as the FIRST and LAST data rows of
# mmpbsa_cluster.txt (single-energy rows:  ID cx cy cz energy), then:
bin/mc_path --input mmpbsa_out/mmpbsa_cluster.txt --outdir path --cutoff 35 --barrier off
```

- nodes = clustered positions; edge cost = |ΔEmin|; edges within `--cutoff` Å
- start = first row (initial state), target = last row (final state)
- outputs `path/path.tsv` (route + cumulative cost) and `path/path.pdb`
  (multi-model PDB for VMD)

## Visualization

```bash
# sampled positions (ChimeraX):
open mcpose/mc_points.pdb
style sphere
color byattribute bfactor palette redblue
# pathway animation: open path/path.pdb (multi-model)
```
