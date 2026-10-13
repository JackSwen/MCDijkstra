# MCDjistra

A **M**onte **C**arlo + **Dijkstra** pipeline for sampling protein–protein
dimer geometries, minimizing each pose, scoring it with MMPBSA, and
extracting the smoothest free-energy pathway between conformational states.
The current example system is the STAT5B dimer with Y699 phosphorylation
(STAT5B-pY699), but the pipeline works on any two-chain complex.

```
mc_pose (C++)                        Monte Carlo dimer poses + clash check
   │
   ▼
pipeline.sh ──► phos_MD.sh           per pose: phosphorylation (VMD) +
   │                                 10 000-step GBIS minimization (NAMD)
   ▼                                 → TOTAL energy per pose
energies.txt                         min/max energy per distance package
   │
   ▼
prepare.sh                           extract the last minimized frame per pose
   │                                 and split it into complex / chain P / chain Q
   ▼
mmpbsa_withoutvmd.sh                 three-body MMPBSA on the last frames,
   │                                 NO further minimization:
   │                                   Delphi85 (PB) + NACCESS (SASA)
   │                                   + NAMD single-point (VDW)
   ▼
mmpbsa.txt                           binding free energies per pose
   │
   ▼
mmpbsa_analysis.sh                   cluster poses by the Q mass center (1 Å)
   │
   ▼
mc_path (C++)                        Dijkstra smoothest-pathway search
                                     → path.tsv + path.pdb
```

## Repository layout

| Path | Description |
|---|---|
| `src/mc_pose.cpp` | Monte Carlo dimer pose generator with grid-based clash check |
| `src/mc_path.cpp` | Dijkstra-based smoothest-pathway algorithm over the clustered poses (the "Djistra" of MCDjistra) |
| `pipeline.sh` | Drives one `phos_MD.sh` run per accepted pose, collects the final TOTAL energies, summarizes them per moving distance |
| `phos_MD.sh` | Phosphorylation + implicit-solvent minimization for a single pose |
| `script/phosphorylate.tcl` | VMD/psfgen script: grafts the phosphate onto TYR 699 (ring-triad rigid fit), renames TYR → PTR, builds a dry PSF/PDB |
| `script/implicit_min.config` | NAMD GBIS minimization config template (placeholders filled by `phos_MD.sh`) |
| `script/prepare.sh` | Extracts the last (minimized) frame of every pose with VMD and splits it into complex / chain P / chain Q |
| `script/mmpbsa_withoutvmd.sh` | Per-pose three-body MMPBSA using the minimized structures as-is |
| `script/mmpbsa_analysis.sh` | Single-linkage clustering of the poses by Q mass center (1 Å cutoff) |
| `STAT5B_Y699_dimer_P.pdb`, `STAT5B_Y699_dimer_Q.pdb` | Monomer chains (the MC `--fixed` / `--moving` inputs) |
| `Initial-target/` | Reference dimers: the parallel native STAT5B dimer and an antiparallel AF3 model (6MBW) |
| `Config/` | Drop-in NACCESS configuration (`vdw.radii`, `standard.data`) plus CHARMM36m protein topology/parameters |
| `toppar/` | Standard CHARMM36 force-field suite (protein, nucleic acid, lipid, carbohydrate, cgenff, PTR patch stream) |

## Dependencies

External tools that must be installed **before** running the pipeline:

| Tool | Used for | Called as |
|---|---|---|
| [NAMD](https://www.ks.uiuc.edu/Research/namd/) (2.14 or ≥ 3.0.3) | GBIS minimization, single-point VDW evaluation | `namd2` |
| [VMD](https://www.ks.uiuc.edu/Research/vmd/) | phosphorylation (psfgen), last-frame extraction | `vmd` |
| [DelPhi](https://honig.c2b2.columbia.edu/delphi) | Poisson–Boltzmann (Coulombic + polar solvation) | `Delphi85` |
| [NACCESS](http://www.bioinf.manchester.ac.uk/naccess/) | solvent-accessible surface area | `naccess` |
| [PDB2PQR](https://github.com/Electrostatics/pdb2pqr) | PQR files with CHARMM radii/charges | `pdb2pqr.py` |
| a C++17 compiler | `mc_pose`, `mc_path` | `c++` |
| bash + GNU coreutils (`nproc`, `xargs -P`, `awk`) — works on Linux and macOS | the shell pipeline | — |

Tool locations are configurable via environment variables (used by
`script/mmpbsa_withoutvmd.sh`):

```bash
NACCESS=/path/to/naccess \
PDB2PQR=/path/to/pdb2pqr.py \
DELPHI=/path/to/Delphi85 \
./script/mmpbsa_withoutvmd.sh
```

Defaults: `~/Documents/Naccess/naccess`, `~/Documents/pdb2pqr/pdb2pqr.py`,
`Delphi85` on `PATH`.

> **Note on NAMD versions:** the GBIS implicit-solvent engine of NAMD 3.0.2
> crashes in GPU-offload mode. Use NAMD 3.0.3+ or run GBIS on CPU; the
> configs here run on CPU. The scripts call the binary `namd2` — symlink or
> set your shell alias accordingly.

## Build

The C++ tools are single files, no external libraries:

```bash
mkdir -p bin
c++ -std=c++17 -O2 -o bin/mc_pose src/mc_pose.cpp
c++ -std=c++17 -O2 -o bin/mc_path  src/mc_path.cpp
```

## Stage 1 — Monte Carlo pose generation (`src/mc_pose.cpp`)

Places one monomer around the other and keeps only clash-free dimers:

- **Move:** the moving monomer's mass center is sampled on concentric
  shells around the **fixed** monomer's mass center (default 6 shells of
  10 Å covering 10–70 Å). Each *position* = random direction × random
  distance inside the shell; each *rotation* = uniform random rotation
  (Shoemake quaternions) around the moving monomer's own center.
- **Clash check:** a uniform grid over the fixed monomer (cell size =
  clash distance) rejects any pose in which a fixed/moving atom pair is
  closer than `CLASH_MIN_DIST` (compile-time constant, 4.0 Å).
- **Output** in `<outdir>/`:
  - `<DIST>_<POS>_<ROT>.pdb` — accepted dimers; `DIST` is the moving
    distance in Å (the "distance package" identifier used downstream)
  - `pose_0000_0000.pdb` — the native, unmoved dimer
  - `moves.tsv` — every attempt (direction, distance, translation,
    rotation matrix, center, accept/reject status)
  - `levels.txt` — acceptance ratio per shell

```bash
bin/mc_pose --fixed STAT5B_Y699_dimer_P.pdb \
            --moving STAT5B_Y699_dimer_Q.pdb \
            --outdir mc_out \
            --pos 10 --rots 1000 --seed 42
```

## Stage 2 — Phosphorylation + minimization (`pipeline.sh`, `phos_MD.sh`)

For every accepted pose, `phos_MD.sh`:

1. **Phosphorylate** with VMD (`script/phosphorylate.tcl`): grafts the
   phosphate group onto residue Y699 (donor PDB, ring-triad rigid fit),
   converts TYR → PTR, and builds the dry PSF/PDB pair with psfgen.
2. **Minimize** with `namd2` in GBIS implicit solvent for **10 000 steps**
   (config template `script/implicit_min.config`).
3. **Save the final TOTAL energy** (last `ENERGY:` line of the NAMD log)
   into `<pose>/<pose>.energy`.

`pipeline.sh` then collects all energies and writes per-distance summaries:

- `<out_dir>/all.tsv` — every pose: distance, energy, pose name
- `<out_dir>/energies.txt` — `distance  min_energy  min_pose  max_energy  max_pose`

Both scripts support `--jobs N` parallelism (`xargs -P`) and resume
(poses whose `.energy` file exists are skipped). Cores per pose default to
all cores / jobs, override with `NAMD_CORES`.

```bash
# out_dir = mc_out itself, so prepare.sh can find the pose folders there
./pipeline.sh mc_out mc_out --jobs 4
```

## Stage 3 — MMPBSA without further minimization (`script/prepare.sh`, `script/mmpbsa_withoutvmd.sh`)

The minimization result is kept as-is: **no MD and no further minimization
is applied** — the last (minimized) frame is loaded and split.

- `prepare.sh` extracts, per pose, the last frame of the NAMD binary
  trajectory with VMD and writes `lastframe.pdb` (complex), `P.psf/P.pdb`
  (chain P alone) and `Q.psf/Q.pdb` (chain Q alone).
- `mmpbsa_withoutvmd.sh` computes a three-body MMPBSA per pose:

  | Term | Complex | Chains P / Q |
  |---|---|---|
  | Coulombic + polar solvation | DelPhi85 on the pdb2pqr PQR of the complex | same PQR split by chain ID |
  | VDW | last `ENERGY:` line of the existing 10 000-step minimization | NAMD single-point evaluation (minimize 1 step, the step-0 energy is used) |
  | Non-polar solvation | `γ·SASA + β` from NACCESS (γ = 0.0054 kcal/mol/Å², β = 0.92) | same |

  `binding_free_energy = (coul + solv + vdw + nonpol)_complex − (…)_P − (…)_Q`

- Outputs: `mmpbsa.txt` (`name x y z coulombic polar-solvation vdw
  non-polar-solvation binding_free_energy`, with `x y z` the mass center of
  chain Q) and the per-distance summary `mmpbsa_class.txt`.

```bash
cd script
./prepare.sh --jobs 4
./mmpbsa_withoutvmd.sh --jobs 2    # Delphi peaks at ~5 GB RAM per pose
```

## Stage 4 — Clustering + smoothest pathway (`script/mmpbsa_analysis.sh`, `src/mc_path.cpp`)

- `mmpbsa_analysis.sh` clusters the poses by the mass center of chain Q
  (union-find, single linkage, 1 Å cutoff) — the Monte Carlo scheme moves Q
  by mass center first and then rotates, so many poses share nearly the
  same center. Output: `mmpbsa_cluster.txt`
  (`ID cx cy cz min_energy max_energy name_of_min_energy name_of_max_energy`).
- `mc_path` builds a graph over the clusters and runs Dijkstra:
  - **nodes** — cluster positions (MC stage-1 positions; Emin/Emax =
    min/max energy over the stage-2 rotations at that position);
  - **edge** i→j — center distance ≤ `--cutoff` (default 10 Å) **and** the
    barrier rule: if `Emax_j > Emin_i` then `Emax_j > Emax_i`
    (disable with `--barrier off`);
  - **edge weight** — `|Emin_i − Emin_j|` (the smooth-pathway cost);
  - start/target default to the first (initial) and last (final) cluster
    rows; `--from/--to` accept a cluster index, a pose name, or `x,y,z`.
- Outputs in `<outdir>/` (default `path/`): `path.tsv` (clusters with
  cumulative cost) and `path.pdb` (multi-model PDB of the min-energy pose
  of each cluster along the path).

```bash
bin/mc_path --input script/mmpbsa_cluster.txt --outdir path
```

## Quick start (STAT5B-pY699)

```bash
# 0. build
mkdir -p bin
c++ -std=c++17 -O2 -o bin/mc_pose src/mc_pose.cpp
c++ -std=c++17 -O2 -o bin/mc_path  src/mc_path.cpp

# 1. Monte Carlo dimers
bin/mc_pose --fixed STAT5B_Y699_dimer_P.pdb \
            --moving STAT5B_Y699_dimer_Q.pdb \
            --outdir mc_out --seed 42

# 2. phosphorylate + minimize every accepted pose, collect TOTAL energies
./pipeline.sh mc_out mc_out --jobs 4

# 3. MMPBSA on the minimized last frames (no further minimization)
cd script
./prepare.sh --jobs 4
./mmpbsa_withoutvmd.sh --jobs 2

# 4. cluster + smoothest pathway
./mmpbsa_analysis.sh
../bin/mc_path --input mmpbsa_cluster.txt --outdir ../path
```

## Notes & troubleshooting

- **NAMD 3.0.2 GBIS crashes on GPU** ("Low global CUDA exclusion count"):
  use NAMD 3.0.3+ or run GBIS on CPU (the shipped config does).
- **No early-stop criterion** in minimization: the minimizer simply runs
  the requested 10 000 steps (`minTinyStep` errors in namd2 2.14 are
  expected at run end and harmless).
- **DelPhi memory:** each DelPhi85 run peaks at ~5 GB RAM — keep `--jobs`
  modest in `mmpbsa_withoutvmd.sh`.
- **Resume:** all per-pose stages skip poses whose output already exists
  (`.energy` files, `mmpbsa.txt` rows, `prepare.sh` folders), so
  interrupted runs can be restarted safely.
- **`nproc` vs macOS:** `pipeline.sh` falls back to `sysctl -n hw.ncpu`
  when `nproc` is unavailable.

## Data

- `STAT5B_Y699_dimer_P.pdb` / `STAT5B_Y699_dimer_Q.pdb` — the two monomer
  chains used as the Monte Carlo inputs.
- `Initial-target/parallel_STAT5B_Y699_dimer.pdb` — native parallel
  STAT5B-pY699 dimer; `anti_STAT5B_af3-mm-6MBW_dimer_S_antiparallel_protein.pdb`
  — antiparallel AlphaFold3 model (6MBW-based).
- `Config/` — NACCESS library files (`vdw.radii`, `standard.data`) and
  CHARMM36m protein topology/parameters.
- `toppar/` — the standard CHARMM36 force-field distribution (MacKerell
  lab), including the `stream/prot/toppar_all36_prot_na_combined.str` patch
  stream that defines the phosphorylated PTR residue; see `toppar/README.md`
  for its download page.

## License

The pipeline code in this repository is provided as-is. The `toppar/`
directory is the standard CHARMM36 force-field distribution and remains
under its original terms (see `toppar/README.md`).
