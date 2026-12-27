# The Boston Molasses Flood as a dam break: 27 OpenFOAM runs

Dataset version 1.0.0.

## What this is

This dataset holds the output of 27 two-phase flow simulations of a column of liquid that collapses and spreads on flat ground.
The setup is inspired by the Boston Molasses Flood of 15 January 1919.
The runs solve for two incompressible phases (liquid and air) with the volume-of-fluid method, a temperature equation, and a liquid viscosity that depends on temperature.
They start from a verification series with water and go on to a tank with the dimensions of the real one and seven molasses viscosities from 3.7 to 200 Pa s.

The runs are idealised: laminar flow, flat ground, no buildings, and a tank whose wall vanishes at once.
They are not a reconstruction of the disaster.
No source gives the viscosity of the molasses of 1919, so the seven values are estimates from the literature.

The code, the analysis and the figures are in [boston-molasses-foam](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/tree/dataset-v1.0.0) at the tag `dataset-v1.0.0`.

## Contents

Each run is one uncompressed tar file (the fields inside are gzipped), so a single run can be downloaded.

| Archive | mu0 [Pa s] | Cells (x × y) | End / write interval [s] | Run on | CPU time [s] | Revision |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| **Steps 1–4: block of 12 m × 12 m, the first 20 s** | | | | | | |
| `case-step1` (water, no energy equation) | 0.001002 | 360 × 40 | 20 / 0.5 | 2026-11-27 | 56 | `c4c0bd6` * |
| `case-step2` (water, energy equation) | 0.001002 | 360 × 40 | 20 / 0.5 | 2026-11-27 | 63 | `c4c0bd6` * |
| `case-step3` (water, mu(T)) | 0.001002 | 360 × 40 | 20 / 0.5 | 2026-11-27 | 62 | `c4c0bd6` * |
| `case-step4-low` | 20 | 360 × 40 | 20 / 0.5 | 2026-11-27 | 58 | `c4c0bd6` * |
| `case-step4-central` | 55 | 360 × 40 | 20 / 0.5 | 2026-11-27 | 56 | `c4c0bd6` * |
| `case-step4-high` | 200 | 360 × 40 | 20 / 0.5 | 2026-11-27 | 49 | `c4c0bd6` * |
| `case-step4-central-dx025` (mesh study) | 55 | 720 × 80 | 20 / 0.5 | 2026-11-27 | 418 | `c4c0bd6` * |
| **Step 5: the same block, spreading** | | | | | | |
| `case-step5-low` | 20 | 800 × 114 | 600 / 1 | 2026-11-27 | 7,158 | `7fa8048` * |
| `case-step5-central` | 55 | 800 × 114 | 600 / 1 | 2026-11-27 | 6,336 | `7fa8048` * |
| `case-step5-high` | 200 | 800 × 114 | 600 / 1 | 2026-11-27 | 5,845 | `7fa8048` * |
| `case-step5-central-coarse` (mesh check) | 55 | 400 × 57 | 120 / 1 | 2026-11-27 | 281 | `7fa8048` * |
| **The real tank: radius 13.716 m, depth 14.88 m** | | | | | | |
| `case-tank-wedge-low-dy50-600s` | 20 | 394 × 123 | 600 / 0.5 | 2026-12-11 | 12,948 | `e81e985` |
| `case-tank-wedge-central-dy50-600s` | 55 | 394 × 123 | 600 / 0.5 | 2026-12-11 | 12,273 | `e81e985` |
| `case-tank-wedge-high-dy50-600s` | 200 | 394 × 123 | 600 / 0.5 | 2026-12-11 | 11,426 | `e81e985` |
| `case-tank-wedge-jan-sharp-exp2-dy50-600s` | 3.7 | 394 × 123 | 600 / 0.5 | 2026-12-14 | 11,649 | `f294635` |
| `case-tank-wedge-jan-sharp-est-dy50-600s` | 6 | 394 × 123 | 600 / 0.5 | 2026-12-14 | 11,809 | `f294635` |
| `case-tank-wedge-jul-bs78-dy50-600s` | 8 | 394 × 123 | 600 / 0.5 | 2026-12-14 | 11,705 | `f294635` |
| `case-tank-wedge-jul-andrade-dy50-600s` | 6.7 | 394 × 123 | 600 / 0.5 | 2026-12-14 | 11,038 | `f294635` |
| `case-tank-slice-central-dy50-600s` | 55 | 788 × 123 | 600 / 0.5 | 2026-12-11 | 12,782 | `e81e985` |
| `case-tank-slice-high-dy50-600s` | 200 | 788 × 123 | 600 / 0.5 | 2026-12-26 | 5,429 | `4828163` |
| `case-tank-slice-jan-sharp-exp2-dy50-600s` | 3.7 | 788 × 123 | 600 / 0.5 | 2026-12-26 | 6,638 | `4828163` |
| **Mesh checks of the real tank** | | | | | | |
| `case-tank-wedge-central-dy50-dx025` (half the cell width) | 55 | 788 × 123 | 60 / 0.5 | 2026-12-13 | 5,670 | `bdf4625` |
| `case-tank-wedge-jan-sharp-exp2-dy50-dx025` (half the cell width) | 3.7 | 788 × 123 | 60 / 0.5 | 2026-12-14 | 13,626 | `f294635` |
| `case-tank-wedge-central` (first cell of 2 mm) | 55 | 394 × 136 | 600 / 0.5 | 2026-12-11 | 32,948 | `2072988` |
| **Dense output for animations** | | | | | | |
| `case-anim-step2` (water, energy equation) | 0.001002 | 360 × 40 | 15 / 0.04 | 2026-11-27 | 105 | `9ab33b2` * |
| `case-tank-wedge-central-dy50-anim30` | 55 | 394 × 123 | 30 / 0.02 | 2026-12-15 | 2,464 | `b74bdf4` |
| `case-tank-wedge-jan-sharp-exp2-dy50-anim30` | 3.7 | 394 × 123 | 30 / 0.02 | 2026-12-15 | 2,942 | `b74bdf4` |

mu0 is the liquid viscosity at the initial temperature.
The dates are in UTC.

**Revision.**
The runs of the real tank recorded the commit they were prepared from in their file `REVISION`.
The runs marked * are older and recorded none.
For them the table gives a commit whose inputs are byte for byte those of the run; `run-info.json`, copied into `PROVENANCE.json`, gives the full hashes and the settings.
The solver did not change over the whole series.

The record also holds this file, `PROVENANCE.json` (the runs, the packaging, and the size and sha256 of every archive) and `SHA256SUMS`.

### Inside an archive

```text
<run>/
  0.orig/                 boundary conditions and initial fields before the liquid is placed
  0/                      initial fields, and the cell centres C, Cx, Cy, Cz
  <time>/                 alpha.water, U, T, p_rgh at each written time (gzipped ASCII)
  constant/               g, transportProperties, polyMesh/ (the mesh)
  system/                 controlDict, fvSchemes, fvSolution, blockMeshDict, setFieldsDict
  postProcessing/         minimum and maximum of T and muEff over time
  log.*                   output of blockMesh, setFields, writeCellCentres and the solver
  GEOMETRY, REVISION      real tank only: wedge or slice, and the commit
  SHA256SUMS              sha256 of every file above
```

| Field | Content |
| --- | --- |
| `alpha.water` | Volume fraction of the liquid. The name is `water` in the molasses runs too |
| `U` | Velocity [m/s]; one velocity per cell, shared by liquid and air |
| `T` | Temperature [K]; one temperature per cell |
| `p_rgh` | Pressure without the hydrostatic part, p − ρ g·x [Pa] |

**Left out:** `phi`, `alphaPhi0.water`, `muEff`, `nuEff` and `p` at the written times, and the directories `uniform/`.
`muEff`, `nuEff` and `p` follow from the published fields and `transportProperties`.
Without `phi` and `alphaPhi0.water`, a run cannot be continued exactly from a written time.
It can be repeated from t = 0, as the mesh and the initial fields are included.

The solver logs of `case-step5-low`, `-central` and `-high` name the directory `case-step5-*-600s`; it was renamed after the runs.

## The model

| Item | Value |
| --- | --- |
| Solver | `interThermalFoam`, derived from interFoam of OpenFOAM v2312 (build `_c39a0f64-20231220`), in the Docker image `opencfd/openfoam-dev:2312` |
| Method | Volume of fluid (MULES), laminar, incompressible phases, static mesh |
| Machine | Linux host with 16 cores; each run used one process |
| Liquid viscosity | mu(T) = mu0 exp(B (1/T − 1/T0)) |
| Molasses | rho = 1430 kg/m³, Cp = 2050 J/kg/K, kappa = 0.31 W/m/K, B = 8.5 × 10³ K, T0 = 283.15 K (10 °C) |
| Water | rho = 998.2 kg/m³, Cp = 4182 J/kg/K, kappa = 0.598 W/m/K, T0 = 293.15 K; B = 2274 K (Step 3 only) |
| Initial temperatures | Liquid at T0, air at 277.15 K (4 °C) |
| Ground | No-slip, adiabatic |

**Geometry.**

- Steps 1–4: a slice of 180 m × 20 m with square cells of 0.5 m.
- Step 5: a slice of 400 m × 20 m; the first cell on the ground is 0.05 m high.
- Real tank, `wedge`: a wedge of 5° about the axis of the tank, 200 m in radius. The molasses spreads radially.
- Real tank, `slice`: a slice of 400 m. The molasses spreads in one direction.

The dimensions of the tank are those of *Engineering News-Record*, 13 February 1919, p. 353.

**Viscosity variants.**

| Variant | mu0 [Pa s] | Basis |
| --- | ---: | --- |
| `low`, `central`, `high` | 20, 55, 200 | Broadfoot & Steindl (1980) at 10 °C with 76, 78 and 80 % dry substance |
| `jan-sharp-exp2` | 3.7 | Measurement at 10 °C, read off the slides of Sharp, Kennedy & Rubinstein (2016) |
| `jan-sharp-est` | 6 | Lower end of the estimate of Sharp et al. at the collapse |
| `jul-bs78` | 8.0 | Broadfoot & Steindl at 31.4 °C, a day in July |
| `jul-andrade` | 6.7 | `central` moved from 10 to 31.4 °C with mu(T) |

The July variants change mu0 only; the temperatures of the run stay those of January.

## Results

The front is the last column of cells whose liquid depth is at least the threshold h.

| Real tank, wedge | 3.7 Pa s | 6 | 6.7 | 8.0 | 20 | 55 | 200 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Front at h = 0.1 m after 30 s [m] | 139 | 130 | 130 | 126 | 108 | 91 | 74 |
| after 120 s | 131 | 131 | 127 | 127 | 114 | 98 | 82 |
| after 600 s | 117 | 124 | 125 | 127 | 123 | 110 | 95 |
| Depth on the axis at 600 s [m] | 0.13 | 0.16 | 0.16 | 0.17 | 0.23 | 0.31 | 0.44 |

For 8 Pa s and less, the layer becomes thinner than the threshold while its edge moves on, so the front goes back or stands still.
Those fronts do not give the distance reached.

The [README of the repository](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/blob/dataset-v1.0.0/README.md) has the full tables, the comparison with the solutions of Ritter and Huppert (1982, [doi:10.1017/S0022112082001797](https://doi.org/10.1017/S0022112082001797)), the mesh studies and the figures.

## Known limitations

- **Air under the molasses.** The front runs over air, which stays in the first cells above the ground. In Step 5 the first cell under the body of the current holds 26–56 % air after 120 s. The current slips on it; an estimate, not a measurement, puts the effect on the front at 2–5 %. The air is most likely numerical. A first cell of 2 mm makes it worse: in `case-tank-wedge-central` a thin sheet of molasses shoots ahead on a film of air.
- **Heat exchange is not resolved.** After a minute, heat has penetrated 2–3 mm by conduction, far less than a cell. The liquid cools by at most 0.015 K in 600 s in these runs, which says nothing about the cooling of real molasses.
- **Friction of water is not resolved.** The ground is a laminar no-slip wall without a turbulence model or roughness, so the water runs are nearly frictionless.
- **Thin layers.** After about 10 s the layer in Steps 1–4 is one or two cells thick.
- **Outflow.** In the wedges of 8 Pa s and less, a dilute layer leaves through the outlet at 200 m, up to 0.99 % of the volume at 600 s (3.7 Pa s).
- **The two slices at 3.7 and 200 Pa s** were run for a view from above, and no numbers of theirs are reported.

## How to use the data

Check a download, also of a part of the archives (GNU coreutils):

```bash
sha256sum --ignore-missing -c SHA256SUMS
tar -xf case-step4-central.tar
```

- **ParaView** reads the OpenFOAM format: create an empty file `case.foam` in the directory of the run and open it.
- **Python:** `post/` of the repository reads the fields. For example, with [uv](https://docs.astral.sh/uv/), from a checkout of the tag `dataset-v1.0.0`:

  ```bash
  uv run python -m post.metrics /path/to/case-step4-central
  ```

- **To repeat a run**, build the solver from the repository. It is not needed to read the data.

## License

The dataset is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), © 2026 Syota Sasaki, with one exception.
The input dictionaries in `0.orig/`, `system/`, `constant/g` and `constant/transportProperties` are adapted from the damBreak tutorial of OpenFOAM v2312 and are licensed under [GPL-3.0-or-later](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/blob/dataset-v1.0.0/solver/interThermalFoam/COPYING).

The sources of the molasses properties are listed in the [README of the repository](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/blob/dataset-v1.0.0/README.md#molasses-property-sources).

## Citation

Please cite this dataset with the DOI shown on its Zenodo page.

This dataset description and the packaging were prepared with AI assistance.
