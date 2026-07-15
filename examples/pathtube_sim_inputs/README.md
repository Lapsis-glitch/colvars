# Pathtube simulation inputs

Gathered input files for one representative run of each system in the adaptive
path-tube study: the 2D toy potentials, alanine dipeptide (NANMA), chignolin, and
the ribose-binding protein (RBP). Each folder is a self-contained bundle — configs
plus the structure / force-field / coordinate files the configs reference.

All runs require a **pathtube-aware Colvars build** (NAMD linked against the
`colvarbias_pathtube` branch). The `pathtube` bias does not exist in stock NAMD /
Colvars.

**Self-contained & current.** Every config uses **relative paths only** (no absolute
paths), so each bundle runs from its own folder with no editing. The configs are also
updated for the **latest pathtube code**: the removed `adaptMethod` keyword has been
stripped (adaptive mode is contour-only now, so the keyword would otherwise error).
Empty `output/` dirs are pre-created where a config writes there (NAMD does not create
them).

## Layout

```
sim_inputs/
  toy/        mb, tw, dc, lk, bc  — 2D single-particle NAMD toys (tclForces potential)
  nanma/      alanine dipeptide, azpath on (phi,psi), fz3 / path2
  chignolin/  PCCANN distance-PCV miniprotein, path1 / adaptive / fz1
  rbp/        ribose-binding protein, CHARMM36m, TMD + Unbiased (A/B states)
```

The five toy potentials are exactly the model potentials used in the manuscript.

---

## toy/ — 2D model potentials (mb, tw, dc, lk, bc)

Each toy is a single-particle NAMD run whose potential is supplied as a Tcl
`tclForces` script, with the path-tube bias acting on an azpath built from the
particle's (x, y). Fully self-contained and runnable **from the toy's own folder**:

```
cd toy/mb
namd3 run_mb_A.namd        # (the pathtube-aware namd binary)
```

- **mb** — Müller-Brown  ·  **tw** — BCD triple-well  ·  **dc** — dual-channel
  pinched-waist  ·  **lk** — lake (flat basin). Files per toy: `run_<t>_A.namd`
  (NAMD), `colvars_<t>_A.in` (Colvars, incl. the pathtube block), `<t>_potential.tcl`
  (the 2D potential), `par.prm`, `system.psf`, `system.pdb` (minimal 1-atom system),
  `path_*.txt` (the reference path). These are the "A" adaptive-contour stage.
- **bc** — Broad-Collapsed (the manuscript name; source dir `toy/dwell_v5`). One
  surface on which no single fixed tube width works, so its figure compares three
  conditions. Runnable per condition, e.g. `namd3 run_adaptive.namd`:
  - `run_adaptive.namd` + `colvars_adaptive.in` — the self-tuning tube (headline).
  - `run_fixtight.namd` + `colvars_fixtight.in` — prescribed narrow tube (`zmax_0.06.dat`).
  - `run_fixloose.namd` + `colvars_fixloose.in` — prescribed wide tube (`zmax_1.30.dat`).
  - Shared: `dwell_potential.tcl`, `path_dwell_v5.txt`, `par.prm`, `system.psf/pdb`.
  The `run_*.namd` were materialized from the source `run_template.namd` (15M steps,
  dt 0.25); adjust `run NSTEPS` as needed.

The geometric (`_g`) PCV variants appear in the manuscript only as a discussed
limitation, not as bundled runs, so they are not included here. The prescribed "B"
stages, geometric variants, and other exploratory sweeps live under the source tree
(see Provenance).

## nanma/ — alanine dipeptide

azpath / aspath on the (phi, psi) dihedrals, WTM-eABF on `s`, pathtube on `z`.
`fz3` = the ΔF-target=3 kT benchmark on the well-resolved `path2`. Runnable
**as-is from `nanma/`** (all references are relative):

```
cd nanma
namd3 md.namd              # reads md.in, ./path.txt, ./ff/
```

Files: `md.namd`, `md.in` (Colvars), `path.txt` (= the original `path2.txt`),
`ff/` (vacuum.psf, par/top_all22_prot, pcv_frame3.pdb, equilvaco.*). The φ/ψ
monitor colvars are plain (not extendedLagrangian) — this is the config that gives
clean parity, not the earlier over-confined setup.

## chignolin/ — PCCANN distance-PCV miniprotein

Solvated chignolin (ff14SB), distance-based PCV (`z` is O(1), no Jacobian),
`path1` / adaptive / `fz1`. `pcv-fz1.namd` is the fresh run; `pcv-fz1-restart.namd`
resumes from a checkpoint. Run from `chignolin/`:

```
cd chignolin
namd3 pcv-fz1.namd         # writes to output/
```

Structure/coords/params/restart files are under `chignolin/inputs/` (chignolin.psf/pdb,
ff14SB/, solvents/, and the `Equilibration/equilibrate.restart.{coor,vel,xsc}` this run
starts from) and the config references them relatively.

## rbp/ — ribose-binding protein (CHARMM36m)

Four NAMD configs sharing `TOP_files/`: `TMD.{A,B}.conf` (targeted MD, A↔B states)
and `Unbiased.{A,B}.conf`. `TOP_files/` holds `colvars.in` (hinge angle + distanceZ
colvars), `solvate.psf/pdb`, the per-state `Eq.{A,B}.{coor,vel,xsc}`, and `toppar/`
(all 49 CHARMM36m parameter files the confs reference). Run from `rbp/`:

```
cd rbp
namd3 TMD.A.conf           # or TMD.B / Unbiased.A / Unbiased.B
```

`topo_dir` now points at the bundled `$TOP_files/toppar`, and `colvars.in`'s
`refPositionsFile` at `./TOP_files/solvate.pdb` — everything resolves relative to
`rbp/`.

---

## Provenance (original locations, for re-pulling other variants)

| bundle | copied from |
|---|---|
| toy/{mb,tw,dc,lk} | `parity_clean/bench_newflags/toy/<t>/` |
| toy/bc | `parity_clean/bench_newflags/toy/dwell_v5/` (potential/ + configs/; run_*.namd materialized from run_template.namd) |
| nanma | `parity_clean/bench_newflags/nanma/fz3/` (ff & path.txt were symlinks, resolved here) |
| chignolin | run: `parity_clean/chignolin_sweep/path1/adaptive/fz1/`; inputs: `paths_from_giusi/chignolin_PCCANN/forRadu_PCCANN/inputs/` |
| rbp | `~/Gen-COMPAS/examples/3.RBP/NAMD_inputs/` |

Only input files were gathered — trajectories, logs, `.pmf`/`.grad`/`.dat` outputs,
figures, and `.BAK` files were left in the source dirs. Other variants we ran (toy
`_g`/fixedz/dwell/design sweeps, nanma `fz1..fz10` / `nanma25_*` / `nanma_g`,
the full chignolin sweep) remain under the source trees above.
