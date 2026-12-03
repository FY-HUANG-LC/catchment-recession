# Catchment recession

OpenFOAM solvers for *Conservation-induced degeneracy of storage observations and conditional predictability of catchment recession*.

- `recessionRichardsFoam`: baseline Richards solver and a hydrostatic example.
- `recessionRichardsFoamCore`: extended solver with spatially varying recharge and interface-head diagnostics; includes a band-recharge example.

## Build and run

Use OpenFOAM Foundation 7 in double precision on Linux or WSL. Source its environment, then run from the repository root:

```sh
bash openfoam/baseline/Allwmake
bash openfoam/core/AllwmakeCore
(cd openfoam/baseline/cases/hydrostatic && bash Allrun)
(cd openfoam/core/cases/band-recharge && bash Allrun)
```

The examples write `observables.csv` and solver logs. The Python analysis and figure scripts are not included in this version.

The solvers are licensed under GPL-3.0-or-later; see the licence in each solver directory.
