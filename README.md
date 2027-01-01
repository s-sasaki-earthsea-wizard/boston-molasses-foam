# Boston Molasses Flood 2D — OpenFOAM v2312

2D VOF dam-break of a viscous liquid column that exchanges heat with the
surrounding atmosphere and whose viscosity depends on temperature. The setup
is inspired by the Boston Molasses Disaster (15 January 1919).

Every OpenFOAM command runs in Docker; for the simulations the host only
needs `make`, `bash`, `awk` and Docker Compose v2. The post-processing
(`metrics`, `escape`, `prior`, the `readme-*` figures, the animations), the 1D cooling
column (`cooling-runs`, `cooling-anim`, see [Cooling over hours](#cooling-over-hours-1d-column))
and `make test` run on the host with [uv](https://docs.astral.sh/uv/);
rendering the animations also needs `ffmpeg`.

![Step 2: water dam break, liquid coloured by speed and temperature, depth against Ritter's solution](docs/media/dambreak-step2.gif)

*Step 2 (water, energy equation on), 0–15 s in real time. The heat moves with
the liquid: its mean temperature drops by less than 0.01 K. See
[Animations](#animations) for how to read the panels.*

## Quick start

```bash
make docker-build     # build the OpenFOAM v2312 image (base: opencfd/openfoam-dev:2312)
make run-step1        # builds the solver, mesh and initial fields if needed, then runs
make help             # list all targets
```

`run-stepN` depends on the solver binary as a file target, and rebuilds the
mesh and the initialised `0/` after `set_step.sh` when the step changed them,
so a fresh checkout goes from `make run-step4` to results in one command
(after the image is built).

## Make targets

| Target          | Action                                                               |
|-----------------|----------------------------------------------------------------------|
| `docker-build`  | Build the image                                                      |
| `docker-shell`  | Interactive bash in the container (project mounted at `/work`)       |
| `build-solver`  | `wmake solver/interThermalFoam` → `build/bin/interThermalFoam`       |
| `mesh`          | `blockMesh` (mesh of the last set step, e.g. 360 × 40 × 1 cells)     |
| `init`          | Copy `0.orig` → `0`, then `setFields`                                |
| `run-step1..5`  | `set_step.sh N`, re-`mesh`/`init` if the step changed them, clean, run solver |
| `run-anim`      | Copy the inputs to `ANIM_DIR`, run `ANIM_STEP` there with a dense output |
| `anim`          | Render frames, mp4 and GIF of `ANIM_DIR` (host: uv + ffmpeg)         |
| `readme-gif`    | `anim` + copy the GIF to `docs/media/dambreak-stepN.gif`             |
| `metrics`       | Front, volume, bounds of `METRICS_DIRS` (host: uv)                   |
| `readme-fronts` | Plot the fronts of the finished reference runs to `docs/media/fronts-step4.svg` |
| `readme-step5`  | Plot the Step 5 fronts and depth profiles of finished runs to `docs/media/*-step5.svg` |
| `run-tank`      | Step 5 with the real tank in `TANK_DIR`: `TANK_GEOMETRY=wedge` or `slice` (see [the real tank](#the-real-tank)) |
| `readme-tank`   | Plot the fronts and depth profiles of finished tank runs to `docs/media/*-tank.svg` |
| `readme-tank-thin` | The same for the seven viscosities of the wedge to `docs/media/*-tank-thin.svg` |
| `escape`        | Boundary distance d_min(t_r) of a runner against the fronts of `ESCAPE_DIRS` (#16; host: uv) |
| `readme-escape` | `escape` of the seven wedges to `docs/escape/summary.json` and `docs/media/escape-*.svg` |
| `prior`         | Front speeds and radii of `PRIOR_DIRS` against the 35 mph and the prior work (host: uv) |
| `readme-prior`  | `prior` of the seven wedges and the central slice to `docs/prior/summary.json` and `docs/media/{front-speed-tank,radius-prior-work}.svg` |
| `run-tank-collapse` | Dense 0–30 s reruns, written every 0.02 s, of the wedges `central` and `jan-sharp-exp2` for the clip of the collapse (#13) |
| `anim-collapse` | Side view of the collapse of `COLLAPSE_DIRS`, 0–10 s: frames, an mp4 in real time and one at half speed, and a GIF (host: uv + ffmpeg) |
| `readme-collapse` | `anim-collapse` + copy the GIF to `docs/media/collapse-tank.gif` |
| `talk-fonts`    | Fetch the fonts of the [slides](lt-slides/README.md) and subset them (`make -C lt-slides fonts`) |
| `talk-figures`  | Figures of the slides, with Japanese labels, from the seven wedges and the central slice to `lt-slides/slides-jp/assets/figures/` (host: uv) |
| `anim-spread`   | The real tank from above, 0–600 s, by viscosity, wedges and slices (#13): frames, mp4 and GIF in `SPREAD_OUT` (host: uv + ffmpeg) |
| `talk-spread`   | `anim-spread` + copy the GIF to `lt-slides/slides-jp/assets/figures/spread.gif` |
| `cooling-runs`  | Run the 1D cooling column (#9); summary to `docs/cooling/summary.json`, figures to `docs/media/cooling-*.svg` (host: uv) |
| `cooling-anim`  | Heat maps of the cooling column over 12 h (#12): frames, mp4 and GIF into `COOLING_ANIM_DIR` (host: uv + ffmpeg) |
| `readme-cooling-gif` | `cooling-anim` + copy the GIF to `docs/media/cooling-heatmap.gif` |
| `readme-viscosity` | Plot the viscosity sources against the seven variants of the runs to `docs/media/viscosity-sources.svg` (host: uv) |
| `run-rest`      | A flat molasses layer at rest on granite in `REST_DIR`, first cell `REST_DY1` (see [the rest layer](#heat-exchange-with-the-ground-a-layer-at-rest)) |
| `rest-study`    | `run-rest` for the first cells `REST_DY1S` (0.5, 1, 2 and 50 mm) in `case-rest-dy*` |
| `rest-check`    | Compare the rest layers `REST_DIRS` with erfc and the 1D column on the same cells (host: uv) |
| `readme-rest`   | `rest-check` of the `rest-study` runs to `docs/verification/rest-layer.json` and `docs/media/rest-layer.svg` |
| `zenodo-list`, `zenodo-package`, `zenodo-verify` | Count, build and check the archives of the [Zenodo dataset](#dataset-on-zenodo) (host: uv) |
| `zenodo-draft`, `zenodo-status`, `zenodo-publish` | Draft on Zenodo (default: its sandbox), compare it with the package, publish it |
| `clean`         | Remove time directories, solver logs, `postProcessing/`              |
| `clean-all`     | `clean` + mesh, `0/`, `build/` and wmake objects                     |
| `test`          | Tests of `post/`, `cooling/` and `scripts/` (host: uv + pytest; no OpenFOAM) |

Container commands are wrapped as
`docker compose -f docker/docker-compose.yml run --rm -T openfoam ...`,
running as the host UID/GID so that results stay owned by the host user.
If the local file `docker/docker-compose.override.yml` exists, it is added
as a second `-f` (see [Results on another disk](#results-on-another-disk)).

`CASE_DIR` can be overridden to keep runs side by side, e.g.

```bash
cp -r case case-step4          # (without results)
make run-step4 CASE_DIR=case-step4
```

`run-stepN` also takes `MOLASSES_MU` (`low`, `central`, `high` or one of the
four [thin variants](#verification-steps); Steps 4–5),
`MESH_REFINE` (multiplies the cell numbers of the step's mesh, e.g. `2` or
`0.5`; the grading keeps its shape) and `END_TIME` / `WRITE_INTERVAL`
(override the step's `endTime` / `writeInterval` in `system/controlDict`).
`set_step.sh` also reads `GROUND`: `none` (default) keeps the bottom
adiabatic, `granite` holds it at the contact temperature of the liquid and a
granite half-space at `GROUND_T` (default 274.15 K); see
[the rest layer](#heat-exchange-with-the-ground-a-layer-at-rest). A case
copied before `0.orig/T` had a `value` entry on its bottom is refused; copy
the inputs again (`scripts/prepare_anim_case.sh case <dir>`).

### Results on another disk

To keep results on a larger disk (e.g. a NAS), make the `case-*` directory a
symlink before the first run, and mount the symlink's target at the same path
in the container with a local `docker/docker-compose.override.yml`. Keep that
file out of version control (e.g. in `.git/info/exclude`). The Makefile adds
it to every `docker compose` call when it exists, because `docker compose -f`
does not load an override file by itself. The same works for `ANIM_DIR`.

```bash
mkdir -p /mnt/storage/boston-molasses-foam/case-step4
ln -s /mnt/storage/boston-molasses-foam/case-step4 case-step4
cp -rp case/0.orig case/system case/constant case-step4/
make run-step4 CASE_DIR=case-step4
```

```yaml
# docker/docker-compose.override.yml (local only; use absolute paths)
services:
  openfoam:
    volumes:
      - /mnt/storage/boston-molasses-foam:/mnt/storage/boston-molasses-foam
```

### Dataset on Zenodo

The output of 27 runs is on Zenodo:
[doi:10.5281/zenodo.25768998](https://doi.org/10.5281/zenodo.25768998)
(version 1.0.0, 30.8 GB, CC BY 4.0 except the
[dictionaries in its archives](#license)). It holds Steps 1–5, the real tank,
its mesh checks and the dense reruns for the animations, one tar per run.
Please cite that DOI when you use the data.

`zenodo/boston-molasses-foam-v1/` says which files go into it
(`dataset.toml`) and holds the
[README of the record](zenodo/boston-molasses-foam-v1/README.md), its metadata
and the revision, settings and CPU time of every run (`run-info.json`).
Packaging and upload are done by
[zenodo-dataset-publisher](https://github.com/s-sasaki-earthsea-wizard/zenodo-dataset-publisher),
which describes the tokens it needs.

```bash
mkdir -p /mnt/storage/boston-molasses-foam/dist     # the package takes about 30 GB
ln -s /mnt/storage/boston-molasses-foam/dist dist
make zenodo-list                                    # ZENODO_ROOT=<dir> if the case-* are elsewhere
make zenodo-package                                 # the documents must be committed
make zenodo-verify
make zenodo-draft                                   # on the sandbox; ZENODO_ENV=production for Zenodo
make zenodo-publish ZENODO_ENV=production CONFIRM=<id> SUMS_SHA256=<sha256>   # cannot be undone
```

Version 1.0.0 was packaged at the tag
[`dataset-v1.0.0`](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/tree/dataset-v1.0.0),
which the record links to.

## Layout

```text
.
├── LICENSE                  # Apache-2.0; the solver, the case dictionaries, the figures and the text differ (see License)
├── Makefile                 # includes make/*.mk, help/clean/test targets
├── pyproject.toml, uv.lock # Python environment of post/ and cooling/ (uv)
├── make/
│   ├── docker.mk            # compose wrapper, docker-build, docker-shell
│   ├── solver.mk            # build-solver
│   ├── case.mk              # mesh, init, run-step1..5
│   ├── post.mk              # run-anim, anim, readme-gif, metrics, readme-fronts, readme-step5
│   ├── cooling.mk           # cooling-runs, cooling-anim, readme-cooling-gif, readme-viscosity
│   ├── verify.mk            # run-rest, rest-study, rest-check, readme-rest
│   ├── tank.mk              # run-tank, readme-tank(-thin), escape, readme-escape, prior, readme-prior,
│   │                        # run-tank-collapse, anim-collapse, readme-collapse
│   ├── talk.mk              # talk-fonts, talk-figures, anim-spread, talk-spread
│   └── zenodo.mk            # zenodo-list, -package, -verify, -draft, -status, -publish
├── docker/
│   ├── Dockerfile           # opencfd/openfoam-dev:2312 + project overrides
│   ├── docker-compose.yml   # mounts the project root at /work
│   └── entrypoint.sh        # replaces /openfoam/run (see notes)
├── scripts/
│   ├── set_step.sh          # switch a case to step 1..5 (properties, liquidT, bottom of T, mesh, run length)
│   ├── prepare_anim_case.sh # animation case: copy the inputs
│   ├── prepare_rest_case.sh # rest layer: verification/rest-layer/ with the numerics of case/
│   ├── prepare_tank_case.sh # real tank: tank/ with the numerics of case/
│   ├── case_lib.sh          # helpers of the prepare_*_case.sh scripts
│   └── clean.sh
├── post/                    # frames and animations (runs on the host)
│   ├── foamio.py            # ASCII field reader, uniform or graded grid (slice or wedge) from cell centres and points
│   ├── frames.py            # case metadata, fields of one time step
│   ├── analytic.py          # Ritter solution with the wall reflection, Huppert's viscous currents
│   ├── plot.py              # panels (flow, temperature, depth, froude), layout
│   ├── animate.py           # CLI: frames -> mp4 + GIF
│   ├── collapse.py          # CLI: side view of the collapse of the real tank, runs stacked, with their front speeds
│   ├── spread.py            # CLI: the real tank from above, wedges as discs and slices as strips, by viscosity
│   ├── talk_figures.py      # CLI: figures of the slides (Japanese labels): front speeds, drag on a leg
│   ├── metrics.py           # CLI: front, volume, bounds of reference runs; front and depth plots
│   ├── escape.py            # boundary distance d_min(t_r) of a runner against the front (#16)
│   ├── prior_work.py        # CLI: front speeds against the 35 mph, radii against Sharp et al. and Ward
│   ├── rest_layer.py        # CLI: rest layer against the 1D column on the same cells and erfc
│   └── rest_layer_plot.py   # its figure
├── cooling/                 # 1D column: cooling of a liquid layer on the ground over hours (#9)
│   ├── properties.py        # materials (molasses as in Steps 4-5, granite, concrete), Andrade mu(T)
│   ├── column.py            # graded finite-volume column, boundary exchange, implicit Euler
│   ├── analytic.py          # semi-infinite solid: surface step, contact, surface convection
│   ├── sun.py               # solar position, clear-sky irradiance (Haurwitz), cloud factor
│   ├── surface.py           # surface balance: convection forms, sky long-wave, sun
│   ├── weather.py           # air, humidity and sun of 15 January 1919 and 15 July
│   ├── scenario.py          # CLI: the runs, viscosity measures, summary JSON
│   ├── figures.py           # SVG figures of the runs
│   ├── viscosity_sources.py # CLI: figure of the viscosity sources against the variants of the runs
│   ├── fields.py            # every cell of one run and the heat into the molasses, for the heat maps
│   └── animate.py           # CLI: heat maps of both days -> mp4 + GIF
├── docs/media/              # README animations and figures
├── docs/cooling/            # summary.json of the cooling-column runs
├── docs/escape/             # summary.json of the escape distances (#16)
├── docs/prior/              # summary.json of the front speeds and radii against the prior work
├── docs/verification/       # rest-layer.json, the comparison of the rest layer
├── lt-slides/               # slides of the talk (reveal.js, in Japanese); figures through a symlink to docs/media
├── zenodo/                  # the dataset of the runs on Zenodo: what goes into it, its README and metadata
├── verification/rest-layer/ # flat layer at rest: 0.orig/, blockMeshDict, setFieldsDict
├── tank/                    # real tank: setFieldsDict; wedge/ with its blockMeshDict and 0.orig/
├── tests/                   # pytest: post/ on small synthetic cases, mesh and 0/ stamps of the case scripts,
│                            # cooling/ against closed-form solutions, its heat budget and the scenario runs
├── solver/interThermalFoam/
│   ├── COPYING              # GPL-3.0, the licence of the solver and of the case dictionaries
│   ├── Make/{files,options}
│   ├── interThermalFoam.C   # time loop
│   ├── createFields.H       # interFoam fields + T, rhoCp, kappa, muEff
│   ├── TEqn.H               # energy equation
│   ├── updateViscosity.H    # Andrade mu(T), mixture muEff/nuEff
│   ├── UEqn.H, pEqn.H       # laminar momentum with muEff, pressure
│   └── alphaSuSp.H, rhofs.H # hooks required by $FOAM_SOLVERS/multiphase/VoF
└── case/
    ├── 0.orig/              # U, p_rgh, alpha.water, T (pristine)
    ├── constant/            # g, transportProperties
    └── system/              # blockMeshDict, setFieldsDict, controlDict, fvSchemes, fvSolution
```

## Model

Two incompressible immiscible phases (liquid = `water`, `air`), VOF with
MULES interface compression (interFoam v2312), laminar, static mesh.

Energy (mixture, temperature form), properties volume-averaged by `alpha1`:

```text
d(rhoCp T)/dt + div(rhoCp U T) = div(kappa grad T)
rhoCp = alpha1 rho1 Cp1 + (1 - alpha1) rho2 Cp2
kappa = alpha1 kappa1   + (1 - alpha1) kappa2
```

The heat-capacity flux is rebuilt from the MULES mass flux,
`rhoCpPhi = (rhoPhi - rho2 phi)/(rho1 - rho2) (rhoCp1 - rhoCp2) + rhoCp2 phi`,
so it is consistent with the interface advection (also with alpha
sub-cycling). The rhoCp continuity residual is removed implicitly, which keeps
`T` bounded.

Viscosity (Andrade/Arrhenius):

```text
mu1(T) = mu0 exp(B (1/T - 1/T0))       T clipped to [TMin, TMax], mu1 <= muMax
muEff  = alpha1 mu1(T) + (1 - alpha1) mu2
nuEff  = muEff / rho
```

The momentum equation uses `muEff` directly
(`-laplacian(muEff, U) - div(muEff dev2(grad(U)^T))`, the Stokes stress form).
Per PIMPLE iteration: alpha (MULES) → T → mu(T) → U → p_rgh.

### Domain and boundary conditions

y = 0–20 m, z = 0–1 m (1 cell, `empty`); `set_step.sh` sets the length and
the mesh in `system/blockMeshDict`:

- Steps 1–4: x = 0–180 m, Δx = Δy = 0.5 m (360 × 40 = 14,400 cells).
- Step 5: x = 0–400 m, Δx = 0.5 m; Δy = 0.05 m up to y = 2.5 m, growing by
  ~4.9 % per cell to 0.49 m at y = 12 m, 0.5 m above (800 × 114 = 91,200
  cells). The column top lies on a cell face.

Liquid block x, y ∈ [0, 12] m at `liquidT` = 293.15 K (Steps 1–3) or
283.15 K (Steps 4–5), set per step by `set_step.sh` in
`system/setFieldsDict`; air at 277.15 K.

| Patch          | U                             | p_rgh                    | alpha.water                | T                                |
|----------------|-------------------------------|--------------------------|----------------------------|----------------------------------|
| `bottom` (wall) | `fixedValue (0 0 0)`          | `fixedFluxPressure`      | `zeroGradient`             | `zeroGradient` (adiabatic); `fixedValue` at the contact temperature with `GROUND=granite` |
| `left` (wall)   | `fixedValue (0 0 0)`          | `fixedFluxPressure`      | `zeroGradient`             | `zeroGradient` (adiabatic)       |
| `right`, `top` (open)   | `pressureInletOutletVelocity` | `totalPressure p0 0` | `inletOutlet 0`       | `inletOutlet 277.15`             |
| `frontAndBack` | `empty`                       | `empty`                  | `empty`                    | `empty`                          |

### The real tank

The tank of 15 January 1919 was a cylinder 90 ft in diameter with 48 ft 10 in
of molasses (*Engineering News-Record*, 13 February 1919, p. 353), i.e.
13.716 m in radius and 14.88 m deep, against the 12 m × 12 m block of
Steps 1–5. `make run-tank` runs Step 5 with these dimensions in one of two
geometries (`TANK_GEOMETRY`):

```bash
make run-tank MOLASSES_MU=low     TANK_DIR=case-tank-wedge-low-dy50-600s
make run-tank MOLASSES_MU=central TANK_DIR=case-tank-wedge-central-dy50-600s
make run-tank MOLASSES_MU=high    TANK_DIR=case-tank-wedge-high-dy50-600s
make run-tank TANK_GEOMETRY=slice TANK_DIR=case-tank-slice-central-dy50-600s
make readme-tank     # docs/media/{fronts,profiles}-tank.svg from these four runs
```

The four thin variants run in the wedge the same way, e.g.

```bash
make run-tank MOLASSES_MU=jan-sharp-exp2 TANK_DIR=case-tank-wedge-jan-sharp-exp2-dy50-600s
make readme-tank-thin  # docs/media/{fronts,profiles}-tank-thin.svg from the seven wedges
```

Without `TANK_DIR` a run goes to `case-tank-<geometry>-<variant>`.

| | `wedge` | `slice` |
|---|---|---|
| Spreading | radial | plane, as in Steps 1–5 |
| Domain | 5° about the axis, radius 200 m | 400 m × 1 m |
| Cells (x, y) | 394 × 123 | 788 × 123 |
| x = 0 | axis (no wall) | wall |
| Other patches | `front`, `back`: `wedge` | as in Step 5 |

In both, Δx = 0.508 m (27 cells over the radius of the tank), Δy = 0.05 m up
to y = 2.5 m, as in Step 5, and Δy grows to 0.5 m at the top of the
molasses. The output is written every 0.5 s. `TANK_DY1` sets a thinner first
cell, from which Δy grows by 1.2 per cell to 0.05 m; with 2 mm a thin sheet of
molasses shoots ahead on a film of air (see
[Known limitations](#known-limitations)), so the results below keep 0.05 m.
`TANK_REFINE_X` divides Δx, and `GROUND`, `END_TIME` and `WRITE_INTERVAL` work
as for `run-stepN`.

`post/metrics.py` tells a wedge from its mesh points. Its x is then the
radius, its volume that of the full circle (m³), and the reference is
Huppert's axisymmetric current, r_N = 0.894 (g V³ t / 3ν)^(1/8), a
current of fixed volume V; Ritter's front is planar and left out. Because a
radial current thins faster, the table also gives the front at a depth of
0.1 m; `--front-depth 0.1` plots it.

The wedge is a tank that opens on all sides at once, without buildings or
streets. Results: [The real tank: results](#the-real-tank-results).

## Verification steps

| Step | Liquid   | Energy | mu(T) | T0 = initial T [K] | rho [kg/m³] | mu0 [Pa s] | B [K]  | Cp [J/kg/K] | kappa [W/m/K] |
|------|----------|--------|-------|--------------------|-------------|------------|--------|-------------|---------------|
| 1    | water    | off    | off   | 293.15             | 998.2       | 1.002e-3   | –      | 4182        | 0.598         |
| 2    | water    | on     | off   | 293.15             | 998.2       | 1.002e-3   | –      | 4182        | 0.598         |
| 3    | water    | on     | on    | 293.15             | 998.2       | 1.002e-3   | 2274   | 4182        | 0.598         |
| 4    | molasses | on     | on    | 283.15             | 1430        | 20/55/200  | 8.5e3  | 2050        | 0.31          |
| 5    | molasses | on     | on    | 283.15             | 1430        | 20/55/200  | 8.5e3  | 2050        | 0.31          |

Steps 1–4 run 20 s, the wave stage, on the 180 m domain. Step 5 runs the
Step 4 molasses for 600 s on the 400 m bottom-refined domain, the spreading
stage (see [Domain](#domain-and-boundary-conditions)).
T0 is the reference temperature of mu0 in mu(T); each step starts the liquid
at T0. `B = 2274 K` reproduces μ_water(4 °C)/μ_water(20 °C) =
1.5673/1.0016 mPa·s.

The molasses values are literature estimates for cane final molasses: no
source describes the 1919 molasses itself. The wiki page
[Molasses properties](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Molasses-properties) gives the
derivations, the ranges and what was not verified; the sources are listed
[below](#molasses-property-sources).

- The molasses starts at 10 °C, about 5 °C above the air (Sharp, Kennedy &
  Rubinstein 2016), and mu0 is its viscosity at that temperature.
- mu0 comes from the Broadfoot & Steindl (1980) correlation at a shear rate
  of 10 s⁻¹. It is uncertain by about a factor of 3 either way, mainly
  through the unknown solids content, so Steps 4–5 have three viscosity
  variants, selected with `MOLASSES_MU`: `low` (20 Pa s, 76 % dry
  substance), `central` (55 Pa s, 78 %, the default) and `high` (200 Pa s,
  80 %). All other properties, B included, are the same in the three.
- Four thinner variants test the thin end of the January estimate and a
  July what-if. They change only mu0: T0 and the temperatures stay those of
  January, because a run cools by at most 0.013 K in 600 s and the start
  viscosity sets the flow. Their names give the month and the source:

  | `MOLASSES_MU`    | mu0 [Pa s] | Source |
  |------------------|------------|--------|
  | `jan-sharp-exp2` | 3.7        | Measured at 10 °C and 1.5 s⁻¹ (Sharp et al. 2016, experiment 2, read from the plot of their slides); 3.2 Pa s at 10 s⁻¹ with their n ≈ 0.93, kept as read |
  | `jan-sharp-est`  | 6          | Lower end of Sharp et al.'s estimate at the collapse, 6–30 Pa s |
  | `jul-bs78`       | 8.0        | Broadfoot & Steindl as for `central` (78 % dry substance), at 31.4 °C, the July start of the [column](#cooling-over-hours-1d-column); inside Shah's (2017) 6.6–17.8 Pa s at 30 °C |
  | `jul-andrade`    | 6.7        | `central` carried from 10 to 31.4 °C by mu(T) with B = 8.5e3 K, as in the column; an extrapolation of a B fitted at 0–10 °C (B = 7e3–1.2e4 K would give 9.7–2.8 Pa s) |

  Both January values are below `low` (20 Pa s). The thin variants were run
  for [the real tank](#the-real-tank) only.
- B = 8.5e3 K (Ea ≈ 71 kJ/mol) reproduces the threefold viscosity increase
  from 10 to 0 °C reported by Sharp et al. (2016).
- rho, Cp and kappa come from sugar-industry correlations at 80 % solids and
  10 °C; sigma (0.075 N/m) has no effect at this mesh.

![Viscosity against temperature on a log scale: the three rheometer runs of Sharp et al. fall from 139 Pa s at −15 °C to 3.7 Pa s at 10 °C; the Broadfoot & Steindl curves for 76, 78 and 80 % dry substance pass through 20, 54 and 173 Pa s at 10 °C; the seven variants of the runs lie at 10 °C between 3.7 and 200 Pa s](docs/media/viscosity-sources.svg)

*The sources of mu0 against temperature (left) and the seven variants the
runs start from, all at 10 °C (right). The measurements of Sharp et al. are
at 1.5 s⁻¹ and read off their slides; Broadfoot & Steindl is extrapolated
below factory temperatures. `make readme-viscosity`
(`cooling/viscosity_sources.py`).*

Run the three variants in separate case directories:

```bash
make run-step4 CASE_DIR=case-step4-low     MOLASSES_MU=low
make run-step4 CASE_DIR=case-step4-central                    # MOLASSES_MU=central
make run-step4 CASE_DIR=case-step4-high    MOLASSES_MU=high
```

Step 5 the same way, with `make run-step5`.

`set_step.sh` records the variant as `viscosityVariant` in
`constant/transportProperties` (`none` in Steps 1–3, which accept only
`central`).

`set_step.sh` edits entries of `constant/transportProperties`,
`system/setFieldsDict`, `0.orig/T`, `system/blockMeshDict` and
`system/controlDict` in place, keeps comments, fails without touching any
file if an entry is missing, and writes a file only when it changes.

### Molasses property sources

- **Viscosity:** Broadfoot, R. & Steindl, R. J. (1980). Solubility –
  crystallisation characteristics of Queensland molasses. *Proc. Int. Soc.
  Sugar Cane Technol.* 17, 2557–2581 (formula as given by Rackemann 2005 and
  Shah 2017). Measurements of final molasses at 30 °C: Shah (2017).
- **Temperature dependence of the viscosity, initial molasses temperature:**
  Sharp, N., Kennedy, J. & Rubinstein, S. (2016). In a sea of sticky
  molasses: The physics of the Boston Molasses Flood. APS Division of Fluid
  Dynamics, abstract L27.00008; American Physical Society press release
  "Molasses Creates a Stick Situation", 21 November 2016.
- **Density, specific heat, thermal conductivity:** Rouillard (1985),
  Janovskii & Archangelskii (1928) as modified by Rouillard (1985), and
  Watson (1986), as given by Rackemann (2005).
- **Air temperature on 15 January 1919:** NOAA Regional Climate Centers,
  Applied Climate Information System (ACIS), threaded record "Boston Area".
- Rackemann, D. W. (2005). *Evaluation of circulation and heat transfer in
  calandria tubes of crystallisation vacuum pans.* Masters (Research) thesis,
  James Cook University. <https://researchonline.jcu.edu.au/1322/>
- Shah, S. (2017). *An investigation into the viscosity of C-massecuite
  using a pipeline viscometer.* MSc Eng thesis, University of KwaZulu-Natal.
  <http://hdl.handle.net/10413/18480>

## Implementation notes

- **`0.orig` instead of `0`** — `setFields` rewrites `0/` as non-uniform
  lists; keeping the pristine fields in `0.orig` makes `make init` repeatable
  and keeps `0/` out of version control.
- **Own entrypoint** — the upstream `/openfoam/run` sources the OpenFOAM
  environment from `/bin/sh` (dash); the container command leaks into
  `etc/config.sh/setup` as `FOAM_SETTINGS` and fragments of it are `eval`ed
  in `$HOME` before the real command. `docker/entrypoint.sh` clears the
  arguments before sourcing and keeps the nss_wrapper user mapping.
- **Binary location** — `FOAM_USER_APPBIN` is redirected to `build/bin`
  (inside the mount); the default `$HOME/OpenFOAM/...` would vanish with
  `docker compose run --rm`.
- **Solver scope** — laminar only (no turbulence model), static mesh, no LTS,
  no MRF. The VoF headers (`alphaEqn.H`, `alphaEqnSubCycle.H`, …) are taken
  from `$FOAM_SOLVERS/multiphase/VoF` of the installed v2312.
- **`run-stepN` overwrites** the results in `CASE_DIR`; use separate
  `CASE_DIR`s to compare steps.
- **Interface compression `cAlpha 0.5`** (`system/fvSolution`) — with
  `cAlpha 1` the thin (1–2 cell), fast (~20 m/s) layer develops surface
  ripples of up to 0.25 m that are numerical. They grow in time and
  travel at u − c, i.e. they excite the layer's gravity waves. Their
  wavelength (~10–20 cells) follows the mesh instead of converging (6–10 m
  at Δ = 0.5 m, 2–3 m at Δ = 0.25 m). With `cAlpha 0.5` they stay below
  0.03 m and decay, while the mean depth profile is unchanged; the interface
  spreads over 2–3 instead of 1–2 cells.

## Reference runs

OpenFOAM v2312 container on a 16-core Linux host, each run serial (all runs
side by side), results on a CIFS share. Steps 1–4 simulate the first 20 s
(`endTime`, set by `set_step.sh`), the wave stage on the 180 m domain: the
fronts of water and of the low and central molasses come within 1 m of the
open end at x = 180 m after 9.5, 12.5 and 16.5 s (the central one never
reaches the last cell centre, 179.75 m), and the layer that follows is only
one or two cells thick (see [Known limitations](#known-limitations)). Per run on
the 0.5 m mesh: 1,300–1,700 time steps, 50–65 s CPU time, ~35 MB output (40
compressed time directories).

The front is the last column whose liquid depth h = Σ α Δy is at least
0.25 m (half a cell). The table and the figure come from `post/metrics.py`:

```bash
make metrics METRICS_DIRS="case-step1 case-step2 case-step3 case-step4-low case-step4-central case-step4-high"
make readme-fronts    # docs/media/fronts-step4.svg from case-step1 and the three Step 4 runs
```

`make metrics` takes any case with results, but fails before writing
anything when a case did not write a time asked for with `--front-at` or
`--profile-times` (`--allow-missing` goes on and names the absent cases in
the depth panels). `readme-fronts` and `readme-step5` also refuse a run that
did not finish: its solver log must end with `End` and it must have written
the `endTime` of its `controlDict` (`--require-finished`). The front speed
takes the front at 3 and 8 s, interpolated linearly between written times.
In the JSON output (`--json`), undefined values are `null`.

![Front position against time over 20 s: water close to Ritter's frictionless front, the low, central and high molasses viscosities progressively slower](docs/media/fronts-step4.svg)

*Front position of the reference runs (0.5 m mesh) against Ritter's
frictionless front. The runs separate after ~3 s; after 20 s the front of the
high-viscosity molasses is at 133 m. A line stops at the first written front
within 1 m of the outlet.*

| Check                                        | Steps 1–3 (water) | Step 4 low | Step 4 central | Step 4 high |
|----------------------------------------------|-------------------|------------|----------------|-------------|
| Re = √(gH) H / ν₀                            | 1.3·10⁸           | 9.3·10³    | 3.4·10³        | 930         |
| Front speed 3–8 s [m/s] (Ritter: 21.7)       | 20.5              | 15.4       | 12.9           | 8.7         |
| Front at x = 50 / 100 / 150 m [s]            | 3.0 / 5.5 / 8.0   | 3.0 / 6.0 / 9.5 | 3.0 / 6.5 / 11.5 | 3.5 / 9.5 / – |
| Liquid volume until liquid reaches the outlet column [m²] | 144.000 (9 s) | 144.000 (9.5 s) | 144.000 (10.5 s) | 144.000 (15 s) |
| Liquid left at 20 s [m²]                     | 80.5              | 109.5      | 134.5          | 143.9       |
| T bounds [K]                                 | [277.15, 293.15] (Steps 2–3) | [277.15, 283.15] | [277.15, 283.15] | [277.15, 283.15] |
| Max cooling of liquid cells (alpha > 0.99) [K] | 4.5·10⁻³ (Steps 2–3) | 3.4·10⁻³ | 5.0·10⁻³    | 1.4·10⁻²    |
| Max first-cell wall shear [Pa]               | 0.07              | 1.3·10³    | 3.3·10³        | 9.9·10³     |

- alpha stays within [−3.9·10⁻⁵, 1 + 4.3·10⁻⁵] in these six runs on the
  0.5 m mesh (solver logs; the 0.25 m run is in the mesh study below).
- Steps 1–3 give the same front and volume: the energy equation is one-way
  coupled while mu is constant (the Step 1 and Step 2 velocities at t = 5 s
  are bit-identical), and mu(T) changes by 0.01 % in Step 3.
- In these six runs the volume, integrated from the unclipped alpha, deviates
  by at most 1.2·10⁻⁴ m² until liquid reaches the outlet column: until the
  first written time at which the last column holds alpha > 10⁻³ (the
  times in brackets above). That is not the start of the outflow through
  the boundary, which is not measured: liquid below the threshold can leave
  earlier.

**Liquid ahead of the front.** The bottom one or two cells ahead of the
front hold 1–4 % liquid that travels with the air pushed ahead by the
collapse (15–24 m/s just above the layer): a cell has one velocity, so the
liquid in it moves with the air. It adds only 0.02–0.05 m of depth, but a
front taken at h ≥ 0.05 m would run at 17.9 instead of 12.9 m/s for the
central molasses. It shrinks on a 0.25 m mesh (14.1 m/s), so it is
numerical, and the 0.25 m depth threshold leaves it out. It also reaches the
outlet early: the high-viscosity run loses 0.08 m² by 20 s while its front
is at 133 m.

**Mesh study.** Step 4 central on a 0.25 m mesh (720 × 80 cells,
`make run-step4 CASE_DIR=case-step4-central-dx025 MESH_REFINE=2`):

|                                    | 0.5 m (reference) | 0.25 m  |
|------------------------------------|-------------------|---------|
| Front speed 3–8 s [m/s]            | 12.9              | 12.1    |
| Front at x = 50 / 100 / 150 m [s]  | 3.0 / 6.5 / 11.5  | 3.0 / 7.0 / 12.5 |
| Liquid left at 20 s [m²]           | 134.5             | 139.9   |
| Volume deviation until liquid reaches the outlet column [m²] | 1.2·10⁻⁴ (10.5 s) | 2.1·10⁻⁴ (11.5 s) |
| alpha bounds (solver log)          | [−2.5·10⁻⁵, 1 + 4.3·10⁻⁵] | [−3.8·10⁻⁵, 1 + 6.7·10⁻⁵] |
| Max first-cell wall shear [Pa]     | 3.3·10³           | 6.3·10³ |
| Time steps, CPU time               | 1,454, 56 s       | 2,990, 418 s |

Up to x ≈ 100 m (~7 s) the two meshes agree within one write interval
(0.5 s), and the front speeds within 7 %, well below the spread between the
viscosity variants. Later, as the layer thins to one or two cells, the
arrival times differ by ~10 %, less liquid has left by 20 s, and the wall
shear doubles: that stage is not mesh-converged.

### Step 5: spreading stage

```bash
make run-step5 CASE_DIR=case-step5-low     MOLASSES_MU=low
make run-step5 CASE_DIR=case-step5-central                    # MOLASSES_MU=central
make run-step5 CASE_DIR=case-step5-high    MOLASSES_MU=high
make readme-step5     # docs/media/{fronts,profiles}-step5.svg from these three runs
```

Per run: 20,000–25,000 time steps, 1.6–2.0 h CPU time and 2.9 GB of output
(601 compressed time directories). After 300 s the time step stays at
`maxDeltaT` (0.05 s); before that, air still moving from the collapse
(up to 5 m/s at 60 s) limits it, not the liquid.

The reference is Huppert's (1982) similarity solution for a 2D viscous
current of fixed area A on a no-slip bottom, x_N = 1.411 (g A³ t / 3ν)^(1/5)
(`post/analytic.py`). It holds once the current is long and thin and inertia
is negligible. Its front is compared at the simulated front's depth
threshold, 0.25 m, which its profile reaches 1–4 % behind x_N at 600 s. The
wiki page
[Spreading stage](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Spreading-stage)
derives it and discusses the runs in more detail.

![Front position against time over 600 s: after the wave stage the three molasses fronts creep, ahead of Huppert's viscous fronts and approaching them](docs/media/fronts-step5.svg)

*Front position of the Step 5 runs against Ritter's frictionless front and
Huppert's viscous current of the same area, its front also taken at a depth
of 0.25 m (dotted, from 5 s). The wave stage leaves the currents 1.4–1.6
times longer than Huppert's at 30 s; they then creep and approach it from
above.*

![Depth profiles at 30, 120, 300 and 600 s: nearly flat layers at first, approaching Huppert's profiles by 600 s](docs/media/profiles-step5.svg)

*Depth profiles h(x) of the Step 5 runs against Huppert's profiles (dotted).*

| Check                                               | Step 5 low       | Step 5 central   | Step 5 high      |
|-----------------------------------------------------|------------------|------------------|------------------|
| Front speed 3–8 s [m/s] (Step 4, 0.5 m mesh)        | 15.0 (15.4)      | 12.3 (12.9)      | 9.1 (8.7)        |
| Front at t = 30 / 120 / 600 s [m]                   | 266 / 302 / 329  | 202 / 228 / 266  | 144 / 165 / 201  |
| Huppert's front at h = 0.25 m, same times [m]       | 162 / 212 / 285  | 133 / 175 / 238  | 103 / 136 / 186  |
| Front / Huppert's front at t = 120 / 600 s          | 1.42 / 1.15      | 1.31 / 1.12      | 1.21 / 1.08      |
| Growth exponent d ln x / d ln t, 300–600 s; Huppert's front | 0.063; 0.178 | 0.107; 0.188  | 0.138; 0.195     |
| Depth at the wall at 600 s, Huppert [m]             | 0.49, 0.57       | 0.64, 0.70       | 0.86, 0.91       |
| Viscous-film check at 600 s: Re; q / q_lub; γ̇₁ / (3ū/h); τ₁ / (3μ₀ū/h) | 0.79; 1.05; 1.02; 0.94 | 0.42; 1.05; 1.13; 0.85 | 0.15; 1.24; 1.33; 0.81 |
| First-cell α under the body at 120 / 600 s          | 0.74 / 0.96      | 0.56 / 0.89      | 0.44 / 0.63      |
| Largest deviation of the liquid area (unclipped alpha) [m²] | 0.038    | 0.016            | 0.0075           |
| Max cooling of liquid cells (alpha > 0.99) [K]      | 0.015            | 0.013            | 0.015            |
| Time steps, CPU time                                | 25,113, 7,158 s  | 21,772, 6,336 s  | 20,345, 5,845 s  |

- alpha stays within [−6.1·10⁻⁶, 1 + 1.7·10⁻⁴]. The outlet column never
  holds alpha > 10⁻³ at a written time, so the volume check covers all of
  them, but traces of ~10⁻⁴ leave the low run from ~60 s.
- The first 120 s are identical to those of 120 s runs with the same inputs
  (fields compared at 30 and 120 s).
- The viscous-film check takes the body of the current (h ≥ 0.25 m, at least
  20 m from the wall and the front) and compares its flux, its first-cell
  shear rate γ̇₁ = u₁ / (Δy₁/2) and its first-cell stress τ₁ = μ γ̇₁, with the
  alpha-weighted mixture viscosity μ of the solver, with those of a
  half-parabolic lubrication profile of the same depth and mean velocity,
  for which each ratio is 1 (medians; `FilmCheck` in `post/metrics.py`).

**Approach to the viscous current.** Up to ~10 s the fronts follow Step 4.
By 30 s the liquid is a nearly flat layer, 0.55–1.1 m deep and 1.4–1.6 times
longer than Huppert's current; from ~60 s on its body flows at Re < 2, and
from 120 s on its flux is within 25 % of a viscous film's. The current then
creeps and its profile approaches the similarity
profile: by 600 s the fronts are 8–15 % ahead of Huppert's front at the same
depth, and the depths at the wall 6–15 % below Huppert's. The fronts still
grow more slowly than his (t^0.06–0.14 against t^0.18–0.20 over 300–600 s)
while the head start from the wave stage decays. Huppert's front with a time
origin shifted by t₀, fitted at 120 s (t₀ = 715, 361 and 202 s), gives 325,
259 and 197 m at 600 s; the runs reach 329, 266 and 201 m.

**Air under the current.** During the wave stage the liquid overruns air at
the bottom. Under the body, the first cell (0.05 m) holds 35–66 % air at 5 s
(median alpha 0.65, 0.52 and 0.34 for low, central and high) and 26–56 % at
120 s (alpha 0.74, 0.56 and 0.44). At 120 s that is 1.3–2.8 cm of air in the
first cell, and 1.6–3.2 cm counting all the air below the top liquid cell.
The viscosity is alpha-weighted, so the first cell is a weak layer: at
120 s its shear rate is 1.3–1.8 times that of a viscous film of the same
depth and mean velocity, but its stress only 0.8–0.9 times, and the flux of
the body is up to 1.25 times the film's. These ratios are consistent with
an apparent slip at the bottom; they do not measure its effect on the front.
Later the air rises into the layer as a diffuse mixture (alpha ≈ 0.93–0.99
over the depth) and the bottom is wetted again in the low and central runs;
by 600 s the low run is within 6 % of the film (shear rate 1.02, stress
0.94, flux 1.05). See [Known limitations](#known-limitations).

**Mesh check.** Step 5 central for 120 s on a mesh with every cell twice as
wide and tall (400 × 57 cells,
`make run-step5 CASE_DIR=case-step5-central-coarse MESH_REFINE=0.5 END_TIME=120`):

|                                         | Step 5 mesh      | `MESH_REFINE=0.5` |
|-----------------------------------------|------------------|-------------------|
| Front speed 3–8 s [m/s]                 | 12.3             | 12.6              |
| Front at t = 30 / 60 / 120 s [m]        | 202 / 217 / 228  | 211 / 224 / 235   |
| Depth at the wall at 120 s [m]          | 0.73             | 0.73              |
| First-cell α; air in the first cell, below the top liquid cell at 120 s [cm] | 0.56; 2.2, 2.3 | 0.66; 3.4, 3.5 |
| Time steps, CPU time (120 s)            | 11,542, 2,511 s  | 5,043, 281 s      |

The fronts differ by 3–4 % and the depth at the wall not at all, against a
spread of 165–302 m between the viscosity variants at 120 s.

### The real tank: results

Four 600 s runs with the dimensions of the tank (see
[The real tank](#the-real-tank)): the wedge with the three viscosities and the
slice with the central one, all on a first cell of 0.05 m.

![Front position at a depth of 0.1 m over 600 s: the slice runs to 347 m, the three wedges stop between 95 and 123 m, each a little ahead of Huppert's axisymmetric current](docs/media/fronts-tank.svg)

*Front position (last column at least 0.1 m deep) of the tank runs against
Huppert's viscous currents of the same volume at the same depth (dotted, from
5 s) and Ritter's frictionless front of the slice.*

![Depth profiles at 30, 120, 300 and 600 s: the slice keeps a layer 0.7–0.8 m deep, the wedges thin to 0.2–0.5 m on the axis](docs/media/profiles-tank.svg)

*Depth profiles h(x) of the tank runs against Huppert's profiles (dotted);
for the wedges x is the radius.*

| Check | Slice central | Wedge low | Wedge central | Wedge high |
|---|---|---|---|---|
| Front speed 3–8 s, h = 0.25 m [m/s] | 16.3 | 7.3 | 5.7 | 3.5 |
| Front at h = 0.1 m, t = 30 / 120 / 600 s [m] | 258 / 297 / 347 | 108 / 114 / 123 | 91 / 98 / 110 | 74 / 82 / 95 |
| Huppert's front at h = 0.1 m, same times [m] | 165 / 217 / 300 | 81 / 96 / 115 | 72 / 85 / 103 | 61 / 73 / 88 |
| Front / Huppert's front at h = 0.1 m, t = 30 / 600 s | 1.57 / 1.16 | 1.33 / 1.07 | 1.27 / 1.07 | 1.22 / 1.08 |
| Front at h = 0.25 m, t = 30 / 120 / 600 s [m] | 257 / 293 / 338 | 83 / 49 / – | 85 / 83 / 67 | 70 / 76 / 83 |
| Depth at the wall (wedge: on the axis) at 600 s, Huppert [m] | 0.72, 0.81 | 0.23, 0.27 | 0.31, 0.34 | 0.44, 0.47 |
| Largest deviation of the volume, V(600 s) / V₀ | 0.018 %, 0.99982 | 0.069 %, 0.99931 | 0.033 %, 0.99967 | 0.0036 %, 0.99999 |
| First-cell α under the body at 30 / 120 / 600 s | 0.55 / 0.59 / 0.90 | 0.78 / 1.00 / – | 0.63 / 0.65 / 0.88 | 0.49 / 0.49 / 0.56 |
| Max cooling of liquid cells (alpha > 0.99) [K] | 0.013 | 0.009 | 0.009 | 0.010 |
| Time steps, CPU time | 25,283, 12,782 s | 20,338, 12,948 s | 18,203, 12,273 s | 15,918, 11,426 s |

**Radial spreading.** The wedge covers an area that grows with the square of
the radius, so it thins and slows sooner: at 600 s the central front at 0.1 m
is at 110 m, 0.32 times as far as in the slice (347 m), and the molasses on
the axis is 0.31 m deep against 0.72 m at the wall of the slice. The front at
0.25 m goes back once the layer behind it thins below 0.25 m: from 98 m at
12.5 s in the low run, which has no column 0.25 m deep from 355.5 s on, and
from 85 m at 17 s in the central run; the high run's reaches 83 m at 530 s.
The distance reached is that of the front at 0.1 m. Like the front at
0.25 m, it is the farthest column of that depth at each written time, not
the farthest so far, and it goes back once in the four runs: in the high
run, from 63.2 m at 5.0 s to 59.7 m at 5.5 s, and is at 63.2 m again at
7.0 s. In every run its value at 600 s is the farthest it reached.

**Approach to the viscous current.** As in Step 5, the runs leave the wave
stage ahead of Huppert's currents and approach them from above: the wedges
are 22–33 % ahead at 30 s and 7–8 % at 600 s, the slice 57 % and 16 %. On the
axis the wedges are 8–13 % shallower than Huppert's current at 600 s.

**Size of the tank.** The slice is Step 5 with the radius and depth of the
tank, on the same first cell. Its front at 0.25 m is 1.27–1.29 times that of
Step 5 central from 30 to 600 s; Huppert's planar front grows as A^(3/5),
which for 204.2 against 144 m² gives 1.23. Ritter's speed 2√(gH) grows by
11 % (24.2 against 21.7 m/s), the front speed over 3–8 s by 32 %
(16.3 against 12.3 m/s).

**Volume, cooling, air.** The volume stays within 0.07 % of V₀ at every
written time, and the outlet column never holds alpha > 10⁻³. The liquid
cells cool by at most 0.013 K, as in Step 5. The body rides on air in its
first cell at first (alpha 0.49–0.78 at 30 s); the low wedge wets its bottom
by 120 s, the central wedge and the slice mostly by 600 s, the high wedge not
(alpha 0.56). The bias this leaves in the fronts is discussed under
[Known limitations](#known-limitations).

**Mesh check.** Wedge central for 60 s with Δx halved (788 × 123 cells),
against the first 60 s of the 600 s run and of a 600 s run with a first cell
of 2 mm:

```bash
make run-tank TANK_REFINE_X=2 END_TIME=60 TANK_DIR=case-tank-wedge-central-dy50-dx025
make run-tank TANK_DY1=0.002 TANK_DIR=case-tank-wedge-central   # 2 mm
```

| Wedge central | Δx = 0.508 m | Δx = 0.254 m | Δx = 0.508 m, first cell 2 mm |
|---|---|---|---|
| Front at h = 0.25 m, t = 10 / 30 / 60 s [m] | 81.5 / 84.6 / 83.6 | 80.9 / 84.7 / 85.0 | 79.0 / 82.6 / 82.6 |
| Front at h = 0.1 m, same times [m] | 83.1 / 91.2 / 94.2 | 81.7 / 89.5 / 92.8 | 81.0 / 87.1 / 90.7 |
| First-cell α under the body at 30 / 60 s | 0.63 / 0.64 | 0.70 / 0.70 | 0.04 / 0.04 |

Halving Δx moves the front at 0.25 m by −2.6 to +1.7 % and the front at 0.1 m
by −3.9 to −1.1 % at the written times from 3 to 60 s. On the 2 mm first cell
the body rides on a film of air (first-cell alpha 0.04), a thin sheet reaches
the outlet at 124.5 s, and 1.7 % of the volume is gone at 600 s; that mesh is
not used.

### The real tank: thinner molasses

The four [thin variants](#verification-steps) in the wedge for 600 s, on the
mesh of the runs above. The figures add `low`, `central` and `high`; the
table repeats `low` (the others are in the table above):

![Front position at a depth of 0.1 m over 600 s for seven viscosities: the four thin runs reach 126–139 m by 30 s and then stay or go back, the low, central and high runs advance to 95–123 m](docs/media/fronts-tank-thin.svg)

*Front position (last column at least 0.1 m deep) of the seven wedges, from
3.7 Pa s (lightest) to 200 Pa s (darkest).*

![Depth profiles at 30, 120, 300 and 600 s: the thin runs are 0.13–0.17 m deep on the axis at 600 s and thin out to a long edge beyond 150 m](docs/media/profiles-tank-thin.svg)

*Depth profiles h(x) of the seven wedges; x is the radius.*

| Wedge | `jan-sharp-exp2` | `jan-sharp-est` | `jul-andrade` | `jul-bs78` | `low` |
|---|---|---|---|---|---|
| mu0 [Pa s] | 3.7 | 6 | 6.7 | 8.0 | 20 |
| Farthest front at h = 0.25 m [m] (first at [s]) | 70.4 (4.5) | 71.9 (7.0) | 72.4 (7.0) | 73.9 (7.0) | 98.3 (12.5) |
| Last written time with a column 0.25 m deep [s] | 9.5 | 10.0 | 10.0 | 10.5 | 355.0 |
| Front at h = 0.1 m, t = 30 / 120 / 600 s [m] | 139 / 131 / 117 | 130 / 131 / 124 | 130 / 127 / 125 | 126 / 127 / 127 | 108 / 114 / 123 |
| Farthest front at h = 0.1 m [m] (first at [s]) | 140.5 (20.5) | 132.3 (20.5) | 130.3 (25.0) | 127.8 (138.5) | 123.2 (593.5) |
| Depth on the axis at 600 s, Huppert [m] | 0.13, 0.17 | 0.16, 0.20 | 0.16, 0.20 | 0.17, 0.21 | 0.23, 0.27 |
| Volume lost by 600 s, 1 − V/V₀ | 0.99 % | 0.36 % | 0.28 % | 0.19 % | 0.069 % |
| Outlet column first holds alpha > 10⁻³ [s] | 17 | 40 | 238 | – | – |
| Time steps, CPU time | 21,857, 11,649 s | 22,296, 11,809 s | 20,187, 11,038 s | 21,916, 11,705 s | 20,338, 12,948 s |

The values come from `make readme-tank-thin` (`post/metrics.py`); the farthest
fronts and the last time with a column 0.25 m deep are taken from the front
series that `post/metrics.py --json` writes (`front_x`, `front_x_thin`). The
front speed over 3–8 s is left out, because the thin runs' front at 0.25 m
stops advancing after 4.5–7 s.

**The fronts stop measuring the reach.** The thin molasses thins below the
depths of the fronts: by 10–11 s no column of the wedge is 0.25 m deep, and at
600 s the axis is 0.13–0.17 m deep. The front at 0.1 m then goes back, at
3.7 Pa s from 140.5 m at 20.5 s to 117.1 m at 600 s, while the edge of the
layer keeps moving out (profiles above). So for the thin variants the front
at 0.25 m follows the flow only until it is farthest, at 4.5–7 s, and the
front at 0.1 m at most until it is first farthest, at 20.5–25 s from 3.7 to
6.7 Pa s. At 8.0 Pa s that front stands at 127.3 m from 43 s on (one column
farther, 127.8 m, at 138.5 s only) while the edge moves on. Neither gives the
distance reached later. Early on, the thinner the molasses, the farther its
front at 0.1 m: 126–139 m at 30 s against 108 m for `low`. The two July
values, 6.7 and 8.0 Pa s, are at most 4.6 m apart in the front at 0.1 m, the
two January values, 3.7 and 6 Pa s, at most 8.6 m.

**Volume.** The volume is held to 0.002 % up to 10 s in the four runs. Then a
dilute layer of molasses (alpha of the order of 10⁻³) runs ahead along the
bottom and leaves through the outlet at 200 m, faster the thinner the
molasses: 0.99 % of the volume is gone by 600 s at 3.7 Pa s. Almost all of
it leaves there: summed over the liquid fluxes written every 0.5 s, the
outflow matches the volume lost, and the top, 20 m above the ground, takes at
most 0.7 % of it. The thin variants cool by at most 0.008 K. The film and
bed checks of the table above need a body 0.25 m deep and give nothing for
them.

**Mesh check.** `jan-sharp-exp2` for 60 s with Δx halved:

```bash
make run-tank MOLASSES_MU=jan-sharp-exp2 TANK_REFINE_X=2 END_TIME=60 \
    TANK_DIR=case-tank-wedge-jan-sharp-exp2-dy50-dx025
```

Halving Δx moves the front at 0.25 m by −0.9 to +2.9 % at the written times
from 3 to 9.5 s, and the front at 0.1 m by −1.5 to +2.8 % from 3 to 60 s (at
5 / 20 / 60 s: 84.5 / 139.6 / 137.0 m against 84.1 / 140.0 / 135.4 m). The
first written time at which the outlet column holds alpha > 10⁻³ changes from
17 s to 24 s.

### The real tank: escape distance (#16)

How far from the tank did someone have to be to outrun the molasses?
`post/escape.py` takes the front of a run and a runner who waits a reaction
time t_r after the tank opens (t = 0 of the run), then runs straight away at
a constant speed v. The runner is caught when the front reaches them, so a
runner who starts at a distance d from the tank wall x0 escapes only if
d > d_min, with

    d_min = max over t of [ x_f(t) − x0 − v max(0, t − t_r) ]

d_min is the boundary: the front touches a runner who starts at d_min at t*,
the time at which it comes closest. The front is taken as linear between the
written times (every 0.5 s), so the maximum is exact for that front. The
inputs, agreed in
[#16](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/issues/16#issuecomment-7697640895):

- v = 50 m / T₅₀ with T₅₀ = 7.4 s and 9.1 s, the mean 50 m times of men and
  women at age 18 in the FY2025 survey of the Japan Sports Agency (see
  [Data credits](#data-credits)), so 6.76 and 5.49 m/s. The survey has no
  50 m run above age 19; 9.1 s is also close to 10-year-olds (9.27 s for
  boys, 9.67 s for girls).
- t_r from 0 to 5 s, quoted at 1.5 s (a driver braking under surprise,
  Green 2000), with 0.2 s (a sprint start, Tønnessen et al. 2013) to 2.5 s
  (the brake reaction time of the AASHTO stopping sight distance) as the
  range.
- x0 = 13.716 m, the tank wall; the fronts at h ≥ 0.25 m (the main one) and
  h ≥ 0.1 m (the range) of `post/metrics.py`, from the seven wedges above.

```bash
make readme-escape   # docs/escape/summary.json, docs/media/escape-{curve,runner}.svg
make escape ESCAPE_DIRS="case-..." ESCAPE_ARGS="--json out.json"   # other runs
```

![Distance from the tank wall against time for the central wedge: the fronts at 0.25 and 0.1 m rise to about 60 m by 6 s and level off; two runners wait 1.5 s at 30.8 and 36.0 m and then run away, each touching the 0.25 m front once, at 4.5 and 6 s](docs/media/escape-runner.svg)

*The runners who start at d_min of the front at 0.25 m of the central wedge
(55 Pa s), t_r = 1.5 s: the front touches each at t* (dots), and a runner who
starts any farther escapes.*

![Boundary distance against the reaction time from 0 to 5 s, for the seven viscosities, the fronts at 0.25 and 0.1 m and both runners: lines rising by v per second of reaction, the thin viscosities on top and close together, 200 Pa s far below; at 0.25 m the curves of 3.7 to 6.7 Pa s level off at about 56 m from 4.5 s and those of 200 Pa s bend from 3.5 s](docs/media/escape-curve.svg)

*d_min(t_r) of the seven wedges, from 3.7 Pa s (lightest) to 200 Pa s
(darkest); shaded: t_r from 0.2 to 2.5 s, dashed: 1.5 s.*

d_min [m] at t_r = 1.5 s, in brackets at t_r = 0.2 and 2.5 s; after the
semicolon t* at t_r = 1.5 s. Escaping needs a start farther than d_min, and
the values are rounded to 0.1 m, so a value here can be up to 0.05 m short of
the boundary: it is not a safe distance.

| Wedge | mu0 [Pa s] | h ≥ 0.25 m, 50 m in 7.4 s | h ≥ 0.25 m, 9.1 s | h ≥ 0.1 m, 7.4 s | h ≥ 0.1 m, 9.1 s |
|---|---|---|---|---|---|
| `jan-sharp-exp2` | 3.7 | 36.4 (27.6–43.1); 4.5 s | 40.2 (33.0–45.7); 4.5 s | 53.0 (44.2–59.8); 7 s | 60.0 (52.8–65.4); 7 s |
| `jan-sharp-est` | 6 | 35.9 (27.1–42.6); 4.5 s | 39.7 (32.5–45.1); 4.5 s | 50.8 (42.0–57.6); 6.5 s | 57.7 (50.6–63.2); 7.5 s |
| `jul-andrade` | 6.7 | 35.9 (27.1–42.6); 4.5 s | 39.7 (32.5–45.1); 4.5 s | 50.5 (41.7–57.2); 7 s | 57.4 (50.3–62.9); 7 s |
| `jul-bs78` | 8.0 | 35.4 (26.6–42.1); 4.5 s | 39.1 (32.0–44.6); 4.5 s | 49.3 (40.5–56.0); 6.5 s | 55.9 (48.7–61.4); 7 s |
| `low` | 20 | 33.8 (25.0–40.6); 4.5 s | 38.5 (31.4–44.0); 8.5 s | 42.0 (33.2–48.7); 6 s | 47.7 (40.5–53.2); 6 s |
| `central` | 55 | 30.8 (22.0–37.5); 4.5 s | 36.0 (28.8–41.5); 6 s | 35.4 (26.6–42.1); 4.5 s | 39.4 (32.3–44.9); 5 s |
| `high` | 200 | 23.8 (15.0–30.6); 3.5 s | 26.3 (19.2–31.8); 3.5 s | 28.2 (19.5–35.0); 4.5 s | 32.0 (24.9–37.5); 4.5 s |

The values come from `docs/escape/summary.json`, which also holds the curves.

**Each second of reaction time adds v × 1 s.** While the runner starts
before t*, d_min grows by v per second of t_r: from 0.2 to 2.5 s by 15.5 m
(7.4 s) and 12.6 m (9.1 s) in every run. That is comparable to the whole
range of viscosity, 3.7 to 200 Pa s (12.5 and 13.8 m for the front at
0.25 m at t_r = 1.5 s), and less than the choice of the front at 3.7 Pa s
(16.6 and 19.8 m between 0.25 and 0.1 m). Once t_r passes the time at which
a front is farthest, d_min stops growing: a runner who has not started yet
only needs to stand beyond that farthest point (56.6 m from the wall for the
front at 0.25 m at 3.7 Pa s, from t_r = 4.5 s).

**Below 20 Pa s the viscosity hardly matters for the front at 0.25 m.** At
t_r = 1.5 s and 7.4 s, d_min is 33.8–36.4 m from 20 down to 3.7 Pa s, against
30.8 m at 55 Pa s and 23.8 m at 200 Pa s. The front comes closest at
3.5–4.5 s (up to 8.5 s for the slower runner), during the collapse, which
inertia drives. The front at 0.1 m comes closest later (6.5–7.5 s in the thin
runs), and there the thin molasses gives up to 53.0 m (7.4 s) and 60.0 m
(9.1 s) at 3.7 Pa s against 35.4 and 39.4 m at 55 Pa s. The slower runner
needs 2.5–5.2 m more at 0.25 m and 3.8–6.9 m more at 0.1 m.

Limits of these numbers:

- **The runner is not conservative.** A runner who accelerates from rest
  (v(t) = v_max (1 − e^(−t/τ)), τ = 1.2 s, fitted to the same T₅₀) is behind
  the constant-speed one at 2–6 s, where t* lies; on the central wedge at
  t_r = 0 the front at 0.25 m then needs 2.6–3.6 m more
  ([#16](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/issues/16#issuecomment-7697640895)).
  T₅₀ starts at the starting signal, so it includes a reaction of about
  0.17 s, which t_r then counts again (on the safe side).
- **Mesh.** With Δx halved (the 60 s mesh checks above), d_min over t_r from
  0 to 5 s changes by at most 1.2 m (−3.5 to +4.4 %) for the front at 0.25 m,
  and by up to 2.7 m (−10.6 to +3.8 %) for the front at 0.1 m, the largest at
  55 Pa s (3.7 and 55 Pa s;
  `make escape ESCAPE_DIRS="case-tank-wedge-jan-sharp-exp2-dy50-dx025 case-tank-wedge-central-dy50-dx025"`).
- **The ground.** The wedge is open ground without buildings or streets, and
  the air under the molasses biases its front (see
  [Known limitations](#known-limitations)).

### The real tank: front speed and prior work

The accounts of 1919 give the wave a speed of 35 mph (15.6 m/s). It is a
historical estimate, not a measured speed. Sharp, Kennedy & Rubinstein
(2016) showed on the slides of their talk that a gravity current can reach
it without an explosion: 15.5 and 17.0 m/s from Huppert & Simpson (1980) and
von Kármán (1940), both for the start, when the current is as deep as the
tank. The wiki page
[Prior work on the flood](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Prior-work-on-the-flood)
collects these and the other sources. `post/prior_work.py` measures the speed
of the fronts of the tank runs and sets their radius beside the values read
off the slides of Sharp et al. and the video of Ward (2017):

```bash
make readme-prior   # docs/prior/summary.json, docs/media/{front-speed-tank,radius-prior-work}.svg
make prior PRIOR_DIRS="case-..." PRIOR_ARGS="--json out.json"   # other runs
```

The speed is that of the farthest front so far, averaged over each interval
between the written times (0.5 s), at h ≥ 0.25 m and h ≥ 0.1 m. One cell per
interval is 1.02 m/s, so the speeds come in steps of that size. The fronts of
the thin runs go back once the layer thins below their depth (see
[thinner molasses](#the-real-tank-thinner-molasses)); the farthest front so
far does not, so it gives no negative speeds, and the peaks are those of the
fronts themselves.

![Front speed against time over the first 12 s at depths of 0.25 m (top) and 0.1 m (bottom): the wedges peak at 14–17 m/s between 1.5 and 3.5 s and slow down after that; the slice reaches 20–21 m/s and stays above the 35 mph line at 15.6 m/s from 1 to 6 s, below Ritter's 24.2 m/s](docs/media/front-speed-tank.svg)

*Front speed of the tank runs over the first 12 s, wedges from 3.7 Pa s
(lightest) to 200 Pa s (darkest) and the central slice (dashed), against the
35 mph (solid line), the estimates of Sharp et al. for the start (band) and
Ritter's planar speed 2√(gH) of the slice (dashed line).*

| Run | mu0 [Pa s] | Peak at h ≥ 0.25 m [m/s] (interval) | At least 15.6 m/s, h ≥ 0.25 m | Peak at h ≥ 0.1 m [m/s] (interval) | At least 15.6 m/s, h ≥ 0.1 m |
|---|---|---|---|---|---|
| Wedge `jan-sharp-exp2` | 3.7 | 16.3 (2.5–3 s) | 2.5–3 s | 17.3 (2–2.5 s) | 2–3.5 s |
| Wedge `jan-sharp-est` | 6 | 16.3 (2.5–3 s) | 2.5–3 s | 17.3 (2–2.5 s) | 2–3.5 s |
| Wedge `jul-andrade` | 6.7 | 16.3 (2.5–3 s) | 2.5–3 s | 17.3 (2–2.5 s) | 2–3.5 s |
| Wedge `jul-bs78` | 8.0 | 16.3 (2.5–3 s) | 2.5–3 s | 17.3 (2.5–3 s) | 2–3.5 s |
| Wedge `low` | 20 | 15.2 (1.5–2 s) | – | 16.3 (2–2.5 s) | 2–3 s |
| Wedge `central` | 55 | 15.2 (1.5–2 s) | – | 15.2 (1.5–2 s) | – |
| Wedge `high` | 200 | 14.2 (2–2.5 s) | – | 14.2 (1.5–2 s) | – |
| Slice `central` | 55 | 20.3 (2.5–3 s) | 1–6 s | 21.3 (2.5–3 s) | 1–6 s |

The values come from `docs/prior/summary.json`. Where several intervals
share the peak, the table gives the first.

**35 mph is a peak of the first seconds.** The peaks of the wedges,
14.2–17.3 m/s, are of the size of the estimates of Sharp et al. for the
start. The front reaches 15.6 m/s only at 20 Pa s and below, and only for
0.5–1.5 s between 2 and 3.5 s, when the front at 0.1 m is 36–62 m from the
axis, 23–49 m from the tank wall. Just after that, at t* = 3.5–4.5 s, the
front at 0.25 m comes closest to the runners of
[the escape distance](#the-real-tank-escape-distance-16) (t_r = 1.5 s, 50 m
in 7.4 s). The slice, which does
not thin by spreading sideways, stays above 15.6 m/s from 1 to 6 s and peaks
at 20.3 and 21.3 m/s, below Ritter's frictionless 24.2 m/s. Neither has the
streets and buildings of 1919: on open ground the flow spreads like the
wedge, down a street of constant width more like the slice.

**Mesh check.** With Δx halved and the written interval kept at 0.5 s (the
60 s runs of the mesh checks above; one cell per interval is then
0.51 m/s), the peaks stay within one step of the finer mesh: 14.7 and
15.2 m/s at 55 Pa s, 16.3 and 17.3 m/s at 3.7 Pa s (h ≥ 0.25 m and 0.1 m).
The time above 15.6 m/s is not robust: at 3.7 Pa s it doubles at both
depths, from 2.5–3 to 2–3 s at 0.25 m and from 2–3.5 to 1.5–4.5 s at 0.1 m.
15.6 m/s lies between two steps of the coarse mesh (15.2 and 16.3 m/s) but
just below one of the fine mesh (15.7 m/s), so the fine mesh counts
intervals that the coarse one does not. The time also depends on how the
written intervals cut the motion, since each speed is the mean over one
interval: the 0.5–1.5 s above hold for intervals of 0.5 s that start at
whole and half seconds. At 55 Pa s neither mesh reaches 15.6 m/s.

![Radius of the front at a depth of 0.1 m against time on a log scale from 0.5 s to 3 h: the wedges rise to 74–139 m by 30 s and are at 95–127 m at 600 s; Sharp et al.'s inertial radius of 118 m at 35 s and their viscous radii of 77, 141 and 160 m at 35 s, 1 h and 2.8 h; Ward's equivalent radii of 25–80 m lie below every wedge at the times both cover](docs/media/radius-prior-work.svg)

*Radius of the front at h ≥ 0.1 m of the seven wedges against the inertial
(triangle) and viscous (circles) radii of Sharp et al. and the radius of a
circle with the flooded area of Ward (squares), all read off by us.*

**Radius against Sharp et al. and Ward.** At 35 s the front at 0.1 m is
74.9 m (`high`), 91.7 m (`central`), 108.5 m (`low`) and 126.7–137.4 m (the
thin runs) from the axis. The two models of Sharp et al. give 118 m
(inertial) and 77 m (viscous, Huppert's current at about 30 Pa s) at that
time, so the wedges span the gap between them: `high` is close to the
viscous radius, the thin runs are beyond the inertial one. The flooded areas
of Ward, as the radius of a circle of the same area, are 25–80 m, behind
every wedge at the six times that both cover, 3–312 s (at 312 s, 79.8 m
against 89.7–127.8 m); his last time, 612 s, is after the runs end. These
are not like for like:

- Ward's flow meets buildings, Copps Hill and the harbour, and its area need
  not be a circle around the tank. The radii use the area that his map clip
  labels "Area Flooded", 0.020 km² from 5 min 12 s on; the clip shows a
  second, smaller area at those times, which goes with its mean depth
  ([review of PR #23](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/pull/23#discussion_r4929708901)).
- Sharp et al.'s radii are read off their plots. Like the wedge, their models
  assume a full circle on flat ground.
- The fronts at 0.1 m of the thin runs stop following the layer early: from
  3.7 to 6.7 Pa s they go back after 20–25 s, and at 8.0 Pa s the front
  stands at 127.3 m from 43 s on (see
  [thinner molasses](#the-real-tank-thinner-molasses)). So they say nothing
  about the viscous radii at 1 and 2.8 h. The runs end at 600 s.

## Animations

```bash
make run-anim                 # Step 2 in case-anim-step2: 0–15 s, written every 0.04 s
make anim                     # -> case-anim-step2/postProcessing/anim/{frames/,animation.mp4,animation.gif}
make readme-gif               # anim + copy the GIF to docs/media/dambreak-step2.gif
make run-anim anim ANIM_STEP=4                                # another step
make run-anim anim ANIM_STEP=4 MOLASSES_MU=high ANIM_DIR=case-anim-step4-high
make anim ANIM_PANELS=flow,depth,froude ANIM_ARGS='--t-max 10' # other panels
```

`run-anim` copies the inputs of `CASE_DIR` into `ANIM_DIR`
(default `case-anim-step$(ANIM_STEP)`) and runs `run-stepN` there with
`END_TIME` / `WRITE_INTERVAL` set to `ANIM_END` / `ANIM_WRITE`, so the
reference runs keep their own output. `anim` writes the cell centres (`0/C`,
used with the mesh points to recover the grid, uniform or graded) and calls
`uv run python -m post.animate` (see `--help` for speed, resolution, GIF frame
rate, time range, title). Frames are rendered once at 1920 px; the mp4
(H.264, for slides) plays them in real time at 25 fps, the GIF is the same
frames at 960 px and 12.5 fps (~10 MB budget).

Panels, top to bottom, sharing the x axis:

| Panel         | Shows                                                                            |
|---------------|----------------------------------------------------------------------------------|
| `flow`        | Liquid coloured by speed \|U\|, blended with the air colour by alpha; alpha = 0.5 contour |
| `temperature` | Liquid coloured by T, same blending; alpha = 0.5 contour                         |
| `depth`       | Depth h(x) = Σ alpha Δy against Ritter's shallow-water solution                  |
| `froude`      | Froude number of the depth-averaged flow against Ritter (not in the README GIF)  |

The strips keep the true aspect ratio (no vertical exaggeration) and are
cropped to the initial column height; the depth panel carries the thin-layer
detail.

**Temperature.** In Step 2 the heat is carried by the liquid: in the reference
animation run, ≥ 99.5 % of the heat found in cells with alpha < 0.5 belongs to
traces of liquid, and the mean liquid temperature drops by < 0.01 K in 15 s
(Pe = UL/a ~ 10⁹). The panel therefore shows a uniform 20 °C liquid: the VOF
runs carry the heat with the liquid but do not resolve its exchange at the
interface (see [Known limitations](#known-limitations)), and the cooling is
left to the [1D column](#cooling-over-hours-1d-column). The
air is hidden on purpose: with one mixture temperature per cell, air that
shared a cell with liquid traces takes the liquid temperature while holding
< 0.1 % of the heat, and the laminar air flow carries it into warm "plumes"
up to ~8 m above the surface. They are a model artefact, not heating of the
atmosphere.

**Ritter's solution** assumes an infinite reservoir. Here the rarefaction
reaches the wall after t₀ = L/c₀ ≈ 1.1 s (L = 12 m, c₀ = √(gH)), and the
reflected wave invalidates the solution behind its head,
x_r = L + 2c₀t − 3L(t/t₀)^(1/3) (≈ 30 m at 3.2 s, ≈ 116 m at 8 s), shaded in
the panel. Beyond x_r the simulated depth follows Ritter; for t ≲ 1 s the
collapse is non-hydrostatic and deviates from shallow-water theory. Ritter's
solution is frictionless, and so is the water run in practice (see
[Known limitations](#known-limitations)): the agreement does not mean the
front speed or shape is realistic.

### The real tank: the collapse (#13)

![Side view of the collapse of the real tank over the first 10 s: two wedges, 55 Pa s above and 3.7 Pa s below, at true scale with the liquid coloured by speed; the 15 m column falls and spreads, by 4 s it is less than 2 m deep and by 10 s a thin layer with its front at a depth of 0.1 m at 83 and 119 m; below, the speed of that front in steps of 0.5 s rises to 15.2 and 17.3 m/s between 1.5 and 3.5 s, the 3.7 Pa s run above the 35 mph line from 2 to 3.5 s, and falls after that](docs/media/collapse-tank.gif)

```bash
make run-tank-collapse   # reruns of 0–30 s, written every 0.02 s (create the NAS symlinks first)
make anim-collapse       # -> case-tank-wedge-central-dy50-anim30/postProcessing/collapse/
                         #    {frames/,collapse-1x.mp4,collapse-0.5x.mp4,collapse.gif}
make readme-collapse     # anim-collapse + copy the GIF to docs/media/collapse-tank.gif
```

The wedges `central` (55 Pa s) and `jan-sharp-exp2` (3.7 Pa s) of
[the real tank](#the-real-tank) over the first 10 s, one above the other at
true scale; x is the distance from the tank axis. The liquid is coloured by
its speed on one scale for both runs, 0–20 m/s (the liquid of both stays
below 18.5 m/s over these 10 s, checked every 0.1 s), and the triangle marks
the front at a depth of 0.1 m. Below the strips, the speed of the farthest
front so far at that depth, the mean over each 0.5 s, as in
[front speed and prior work](#the-real-tank-front-speed-and-prior-work):
solid up to the clock, faint ahead of it. By 4 s the layer is less than 2 m
deep, and by 10 s it is a line at this scale.

The 600 s runs are written every 0.5 s, 8 frames over the collapse, so the
clip is drawn from reruns of the first 30 s written every 0.02 s
(`run-tank-collapse`; the same mesh and inputs, `END_TIME=30
WRITE_INTERVAL=0.02`). The solver shortens its time step to land on each
written time, so the reruns are not bit-identical to the 600 s runs. At the
times both write over these 10 s (every 0.5 s), the fronts at 0.1 m are
within one cell (0.51 m) of the 600 s runs at 3.7 Pa s and within two cells
at 55 Pa s; the peak speeds (15.2 and 17.3 m/s) are the same, and so are the
intervals above 15.6 m/s at 0.1 m (none at 55 Pa s, 2–3.5 s at 3.7 Pa s).

`post/collapse.py` (`python -m post.collapse --help`) renders the frames once
at 1920 × 1142 px; `collapse-1x.mp4` plays them in real time (50 fps) and
`collapse-0.5x.mp4` at half speed (25 fps), both H.264 for the talk; the GIF
is every fourth frame at 960 px and 12.5 fps, in real time, from the frame at
0 s to the one at 10 s, which it holds for 1.5 s as the mp4s do (144 frames,
11.52 s, 1.0 MB). Rendering twice gave the same bytes for the 501 frames, both
mp4 files and the GIF (matplotlib and ffmpeg 6.1.1 of this host; other
versions may differ).

### The real tank: the spread from above (#13)

This clip is made for the [slides](lt-slides/README.md), so its labels are
Japanese. It shows the wedges (as discs) and the slices (as strips on both
sides of the middle of the column) at 3.7, 55 and 200 Pa s over 0–600 s, all at
one scale and with one scale of depth, in five classes from 0.01 m up.

```bash
# The slices at 3.7 and 200 Pa s; the other four runs are those of "The real tank"
make run-tank TANK_GEOMETRY=slice MOLASSES_MU=jan-sharp-exp2 TANK_DIR=case-tank-slice-jan-sharp-exp2-dy50-600s
make run-tank TANK_GEOMETRY=slice MOLASSES_MU=high           TANK_DIR=case-tank-slice-high-dy50-600s
make anim-spread         # -> case-tank-wedge-jan-sharp-exp2-dy50-600s/postProcessing/spread/
make talk-spread         # anim-spread + copy the GIF to lt-slides/slides-jp/assets/figures/spread.gif
```

The runs are 2D: the discs and strips repeat h(r, t) and h(x, t) around the
axis and across, and no run computes the plan view itself. The first minute
plays at 5 times real time and the rest at 50 times, which every frame states.
The number next to each panel is the farthest the front has been so far at a
depth of 0.1 m, from the axis or the middle of the column; "400 m〜" means that
it has reached the end of the domain of the slice.

| Farthest front at 0.1 m by 600 s | 3.7 Pa s | 55 Pa s | 200 Pa s |
|----------------------------------|----------|---------|----------|
| wedge [m]                        | 140      | 110     | 95       |
| slice [m]                        | > 400    | 347     | 264      |

At 3.7 Pa s the front of the slice reaches the end of the domain at about 24 s, and
46 % of the liquid has left through it by 600 s: from then on the strip is
shallower than an unbounded layer would be. The other five runs lose at most
1 % (the wedge at 3.7 Pa s; the others keep their volume).

The mp4 (1920 × 920 px, H.264) and the GIF (1080 px) hold the same 229 frames
at 10 fps, the last one for 3 s. Rendering twice gave the same bytes for the
frames, the mp4 and the GIF, with the versions of this host as above.

## Cooling over hours: 1D column

The VOF runs cover the first 10 minutes, and they cannot tell how much the
molasses cools even within those: the street is adiabatic in Steps 1–5, air-side
convection and radiation are not modelled, and the thermal boundary layers
are far thinner than the cells (see [Known limitations](#known-limitations)). How
much it cooled and thickened, on contact with the street and over the hours
of the rescue (the American Physical Society press release of 2016 puts
forward that cooling after sunset did; quoted in
[ADR-0001](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/ADR-0001-Cooling-check-with-a-1D-column)),
is therefore checked with a separate 1D column
(issue #9): a layer of molasses at rest on the street, cooled from above by
the air and the sky and from below by the street, for 12 h from the
collapse at 12:40 EST. 15 January 1919, with the air readings of the day, is
compared with 15 July, with the hourly normals of 1991–2020.

```bash
make cooling-runs   # 240 runs, ~20 s with 16 jobs -> docs/cooling/summary.json, docs/media/cooling-*.svg
```

The inputs, their sources and the values adopted are on the wiki page
[Cooling-column inputs](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Cooling-column-inputs); why the convection
correlations differ, on
[Why convection coefficients differ](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Why-convection-coefficients-differ).
Base case: molasses at the air temperature at 12:40 + 5 °C (11.2 °C in
January, 31.4 °C in July) on 0.15 m of granite over concrete (1 °C and
24 °C), convection after Clear et al. (2001) over a 30 m fetch with a wind of
2 m/s at 3 m, a clear sky (Swinbank) and clear-sky sun (Haurwitz),
emissivity 0.95, albedo 0.07. Each thickness is also run with only the
surface or only the ground exchange, and with one uncertain input at a time
at the end of its range.

The viscosity is given relative to the start (Andrade, B = 8.5·10³ K);
multiplied by the viscosity at the start (48 Pa s in January, 6.7 Pa s in
July for the central μ₀ of Steps 4–5) it gives Pa s. The *flow-weighted*
viscosity is that of a uniform layer that carries the same flux in a slow
gravity-driven flow, H³ / (3 ∫ (H − z)² / μ dz); it weights the bottom,
where the shear is largest.

![A 10 cm layer over 12 h, 15 January 1919 and 15 July: maps of viscosity and temperature against time and height, and the heat into the molasses](docs/media/cooling-heatmap.gif)

*The base run of a 10 cm layer, 25 simulated minutes per second. "Whole layer"
is the flow-weighted viscosity. The temperature maps add the top 10 cm of the
ground. The heat into the molasses comes from the sun, from the air and the sky
(convection and net long-wave), and from the ground, whose curve starts below
the axis: the street takes heat fastest on contact. `make cooling-anim` renders
it, also as a 1920 px mp4 for slides; `COOLING_ANIM_ARGS='--thickness 0.02'`
takes another layer, `'--at 18:40'` writes a still. With the same versions of
Python, matplotlib and ffmpeg the files come out byte for byte the same.*

![Flow-weighted and surface viscosity of layers of 2 cm to 1 m against clock time, 15 January 1919 and 15 July](docs/media/cooling-viscosity.svg)

Flow-weighted viscosity of the base runs:

| Layer | 15 Jan: flow-weighted at 15:40 / 18:40 / 00:40 | doubled at | 15 Jul: at 15:40 / 18:40 / 00:40 | doubled at |
|-------|-----------------------------------------------|-----------|---------------------------------|-----------|
| 2 cm  | ×1.60 / ×2.78 / ×4.20 | 16:27 | ×0.44 / ×0.83 / ×1.92 | — |
| 5 cm  | ×1.47 / ×2.30 / ×3.48 | 17:33 | ×0.58 / ×0.80 / ×1.74 | — |
| 10 cm | ×1.41 / ×1.72 / ×2.55 | 20:39 | ×0.89 / ×0.85 / ×1.38 | — |
| 20 cm | ×1.31 / ×1.42 / ×1.70 | —     | ×1.12 / ×1.09 / ×1.17 | — |
| 50 cm | ×1.14 / ×1.19 / ×1.27 | —     | ×1.09 / ×1.11 / ×1.15 | — |
| 1 m   | ×1.07 / ×1.10 / ×1.14 | —     | ×1.05 / ×1.06 / ×1.09 | — |

| Layers of 50 cm and more            | 15 January 1919        | 15 July                |
|-------------------------------------|------------------------|------------------------|
| Bottom, on contact with the street  | 4.1 °C, ×2.15          | 26.3 °C, ×1.62         |
| Surface, warmest in the afternoon sun | 19.0 °C              | 58.2 °C                |
| Surface viscosity doubled at        | 17:17 (sunset 16:35)   | 22:04 (sunset 19:20)   |
| Surface at 00:40                    | −3.2 °C, ×4.95         | 21.4 °C, ×2.57         |

![Viscosity through a 20 cm layer at 1, 3, 6 and 12 h after the collapse](docs/media/cooling-profiles.svg)

- **The street stiffens the bottom at once.** Two semi-infinite bodies in
  contact take a constant temperature between theirs, weighted by their
  effusivities; the granite at 1 °C takes the bottom of the molasses to
  4.1 °C and doubles its viscosity on contact. This, not the air, is what
  sets January apart: in July the bottom stiffens by ×1.6. Within the
  10 minutes of the VOF runs, the flow-weighted viscosity of a layer at rest
  rises to ×1.50 (2 cm) and ×1.31 (5 cm) in January; whether a flowing layer
  cools as fast, the column does not show.
- **The sun thins the top in the afternoon, the clear sky stiffens it after
  sunset.** On a thick layer the surface viscosity doubles 43 min after
  sunset in January; in July it doubles too, 2 h 44 min after sunset. The
  thickening of the surface after sunset is not peculiar to winter. (On
  layers of a few centimetres the street cools the top as well, and it
  doubles earlier: 16:06 for 2 cm in January.)
- **Only thin layers thicken as a whole within the evening.** In January the
  flow-weighted viscosity of 2–5 cm doubles between 16:27 and 17:33, of
  10 cm by 20:39; layers of 20 cm and more reach ×1.70 at most in 12 h. In the
  July base runs no layer doubles in 12 h, but 2 cm comes close (×1.92 at
  00:40): with the ground at 21 °C instead of 24 °C it doubles at 23:20, with
  a street of concrete only or of granite only at 00:07 and 00:29, and 5 cm
  with the ground at 21 °C at 00:29. Whether thin layers double in July
  depends on the ground assumed. In absolute terms a 5 cm layer reaches about
  170 Pa s by 00:40 in January and 12 Pa s in July (central μ₀, base runs).
- **The ground is the input that matters most.** For 10 cm at 18:40 in
  January the flow-weighted viscosity ranges ×1.40–×1.87 over a ground of
  −0.5 to 5 °C (base ×1.72), and a street of concrete only lowers it by 5 %;
  in January every other input moves it by 4 % or less, the convection forms
  (bulk, McAdams as an upper bound) by less than 1 %. In July the ground
  moves it by +13 % and −8 % (21 and 26 °C), and the surface inputs matter
  more: a wind of 4 m/s by +7.5 %, a cloud cover of 0.65 by +6.7 %, McAdams
  by −4.5 %, the bulk form by −3.1 %. At the surface clouds (0.65) matter
  most in January (×2.10 instead of ×2.91), the wind in July (4 m/s: +19 %).

![Flow-weighted and surface viscosity of a 10 cm layer at 18:40 for one changed input at a time](docs/media/cooling-sensitivity.svg)

![Convection, net long-wave, absorbed sun and net loss at the surface of a 10 cm layer](docs/media/cooling-surface-terms.svg)

Limits of the column: the molasses is at rest (no flow, no mixing), the
ground and the molasses start uniform, the sky is clear and the wind
steady. B fits the factor 3 between 0 and 10 °C of the press release, and
every run leaves that range (the summary flags each run): below 0 °C
(January surfaces, down to −5.1 °C in the base runs) the press release
reports a steeper rise for the molasses it measured, so if that holds here
the January ratios there are underestimated; the July base runs extrapolate
B to 19.6–58.2 °C.

Numerical checks over the 12 base runs, the four viscosity measures and
every 10-min output: halving the time step (30 to 15 s) changes the ratios
by at most 0.48 % (at the surface in the first 10 min) and by 0.12 % from
1 h on; cells of half the size, by at most 0.03 %. The doubling times move
by at most 0.16 min with the time step and 0.06 min with the cells;
interpolating them between the 10-min outputs puts them off by up to
0.28 min (against outputs every 30 s). In every run the heat budget closes
to 1.0·10⁻¹⁰ of the largest change of the heat content of the molasses.

## Heat exchange with the ground: a layer at rest

This section checks the heat exchange with the ground in the VOF solver.
With `GROUND=granite`, `set_step.sh` holds the bottom of `T` at the
temperature two semi-infinite bodies take at once on contact, weighted by
their effusivities e = √(k ρ c_p):

```text
T_c = (e_l T_l + e_g T_g) / (e_l + e_g)
```

For the molasses at 10 °C (e = 953 J m⁻² K⁻¹ s⁻¹ᐟ²) on granite at 1 °C
(2,177; the January ground of the 1D column, `GROUND_T`), T_c = 3.74 °C
(276.8907 K), where mu is 1.97 times mu0. The value holds for the granite
while its conduction length √(a t) (31 mm after 600 s) is small against the
0.15 m of granite of the column, and for the molasses while √(a t) since
its arrival (8 mm after 600 s) is small against the depth of the current
(0.3–0.9 m in Step 5). The patch also lies under the air ahead of the front,
which barely exchanges heat with it.

The verification case is a flat layer of molasses, about 0.6 m deep under
air, at rest on that bottom: one column of cells
(`verification/rest-layer/`, 0.5 m wide, closed sides) with the numerics of
`case/` and the Step 5 molasses. The first cell is `REST_DY1` (at most
0.05 m); the cells grow by 1.2 up to 0.05 m, the first cell of Step 5, and
the surface goes to the nearest face of the uniform cells above them.
`post/rest_layer.py` compares the lower half of the layer (the upper half
also loses heat to the air) with the 1D column on the same cells (same fixed
bottom, time step `maxDeltaT` = 0.05 s) and with the erfc solution of a
half-space. `scripts/prepare_rest_case.sh` records the ground (`GROUND`,
`GROUND_T`) in the case; the figure states it, and `post/rest_layer.py`
checks that it gives the temperature of the bottom.

```bash
make rest-study     # first cells 0.5, 1, 2 and 50 mm in case-rest-dy*, 7-8 s CPU each
make readme-rest    # docs/verification/rest-layer.json, docs/media/rest-layer.svg
```

![Temperature of the cells near the bottom at 60 and 600 s against erfc, and the heat taken from the layer and the stiff layer of the momentum equation over time, against their exact values, for first cells of 0.5, 1, 2 and 50 mm](docs/media/rest-layer.svg)

*Rest layer on granite, runs prepared at bd97015. Heat lost through the
bottom and the stiff layer seen by the momentum equation are divided by
their exact values over the erfc profile (1.59 mm at 60 s, 5.02 mm at
600 s for the stiff layer).*

| First cell | Cells | Heat lost ÷ exact, 60 / 600 s | Bottom flux ÷ exact, 60 / 600 s | Stiff layer, 60 / 600 s [mm] | Largest \|T − erfc\|, 60 / 600 s [K] | Largest \|T − column\|, 10 s; 60–600 s [K] |
|---|---|---|---|---|---|---|
| 0.5 mm | 40 | 0.992 / 0.997 | 1.000 / 0.998 | 1.64 / 5.12 | 0.016 / 0.006 | 6.5e-05; 5.4e-06 |
| 1 mm | 37 | 0.982 / 0.995 | 1.007 / 0.999 | 1.67 / 5.14 | 0.043 / 0.010 | 7.9e-05; 6.6e-06 |
| 2 mm | 33 | 0.949 / 0.990 | 1.039 / 1.001 | 1.75 / 5.20 | 0.150 / 0.022 | 3.8e-05; 5.5e-06 |
| 50 mm | 20 | 0.089 / 0.275 | 0.178 / 0.537 | 12.40 / 13.15 | 0.032 / 0.140 | 1.9e-06; 4.1e-06 |

- **The solver conducts through the fixed bottom as the column does.** On
  the same cells the two agree to 8·10⁻⁵ K at 10 s and to 7·10⁻⁶ K from 60 s
  on (T is written with 8 digits, i.e. to 10⁻⁵ K); the 10 s difference is
  the start of the run, where the VOF time step grows from 10⁻³ s. The
  errors against erfc are those of the cells and the same in both. alpha
  stays in [0, 1] and the largest speed is 1.6·10⁻⁴ m/s.
- **The first cell of Step 5 (50 mm) hardly cools.** Its centre lies outside
  the thermal layer, so its temperature is close to erfc there (the small
  pointwise error), but it takes 9 % of the heat the half-space loses by
  60 s and 28 % by 600 s. With 1 mm it takes 98 % and 99.5 %.
- **On the same cell the momentum equation stiffens too much.** The bottom
  face carries the viscosity of T_c, and laplacian(muEff, U) applies it over
  half the first cell from the first instant: a stiff layer
  Σ d (1 − mu_i / mu_f) of 12.4 mm at 60 s against 1.59 mm. A film of depth h
  carries about 3 δ / h less: 6.2 % instead of 0.8 % for 0.6 m. A coarse
  first cell therefore overstates the stiffening of the flow and understates
  the cooling at once; with 1 mm the stiff layer is 5 % too thick at 60 s and
  2 % at 600 s.
- **The last pressure corrector needs one iteration at least on fine cells.**
  With the `fvSolution` of `case/` it often stops after 0 iterations (its
  initial residual of 2–7·10⁻⁸ is below the tolerance 10⁻⁷), and on 1 mm cells
  the flux imbalance it leaves piles up: in a run of the 1 mm layer with that
  `fvSolution`, alpha reached 1.81 near the bottom after 600 s at rest (1.16
  with the energy equation off). The rest layer sets `minIter 1` on
  `p_rghFinal`; `case/` keeps its settings, which produced the Step 1–5
  results. A bottom-refined Step 5 mesh needs the same and its own check of
  the alpha bounds.

The spreading runs keep the adiabatic bottom, the default: the ground was
dropped from the VOF runs on 2026-12-13
([#7](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/issues/7#issuecomment-7674432569)),
because the first cell of 50 mm takes only 9–28 % of the heat (table above)
and a first cell fine enough for the heat brings back the sheet of molasses on
a film of air of #6 (see [Known limitations](#known-limitations)). The cooling
by the street is the 1D column's; `GROUND=granite` and this check stay in the
repository.

## Known limitations

- **Interfacial heat transfer is not resolved at Δ = 0.5 m.** The conductive
  penetration depth √(κ t / ρCp) is ~2.5 mm (molasses) to ~2.9 mm (water)
  after one minute, i.e. far below one cell; what exchange there is happens in the
  mixed interface cells. In the reference runs the liquid cells
  (alpha > 0.99) cool by ≤ 0.014 K within 20 s and mu(T) changes by ≤ 0.15 %, so
  Steps 2–4 verify the code path rather than predict cooling. Step 5 (first
  cell 0.05 m) does not change this: ≤ 0.015 K within 600 s. Cooling-driven thickening (minutes
  to hours) needs resolved thermal boundary layers, air-side convection and
  much longer runs. At the ground the rest layer puts numbers on it (see
  [the rest layer](#heat-exchange-with-the-ground-a-layer-at-rest)).
- **Bottom friction is effectively absent for water.** The bottom is a
  laminar no-slip wall (no turbulence model, wall function, roughness or
  friction law), so the wall shear is μ u₁ / (Δy/2) with the first-cell
  velocity u₁. In the Step 2 animation run it is ~0.05 Pa, while a Manning
  estimate (n = 0.015) gives ~200–260 Pa at Re = uh/ν ~ 10⁷: the water front
  runs nearly frictionless (front speed 94 % of Ritter's 2√(gH)). For the
  molasses it reaches 1.3, 3.3 and 9.9 kPa (low, central, high), but it
  depends on the mesh (6.3 kPa for the central molasses on a 0.25 m mesh),
  because the laminar boundary layer √(ν t) (~12, 20 and 37 cm after 1 s) is
  not resolved by the 0.5 m cells.
- **Thin-layer stage not resolved in Steps 1–4.** From ~10 s on, the
  molasses layer is one or two cells thick, which is where the viscosity
  matters most and where the 0.5 m mesh is not converged (see the mesh study
  under [Reference runs](#reference-runs)). Steps 1–4 therefore stop at 20 s;
  Step 5 follows the spreading on a bottom-refined mesh and a longer domain.
- **Air trapped under the spreading molasses (Step 5).** The first cell under
  the body of the current holds 35–66 % air at 5 s and 26–56 % at 120 s (see
  [Step 5](#step-5-spreading-stage)). Through the alpha-weighted viscosity it
  lets the current slip at the bottom: at 120 s the first-cell stress is
  0.8–0.9 times, and the flux of the body up to 1.25 times, that of a viscous
  film. If the extra flux acted like a viscosity lower by the same factor,
  the front would move ~2–5 % further (x_N ∝ ν^(−1/5)); this is an estimate,
  not a measurement. It is most likely numerical: Step 4 on square cells
  shows no such layer while the current is several cells deep, and the air in
  the first cell depends on the cell size (central at 120 s: 3.4 cm in a
  0.1 m first cell, 2.2 cm in a 0.05 m one). Cause: the no-slip ground holds
  back the lowest row of cells at the front, the rows above close over the air
  in it, and one velocity per cell keeps it there. A first cell of 2 mm makes
  it worse: a thin sheet of molasses shoots ahead on a film of air. A ground
  that brakes only the wet cells (tested, not adopted) wets it on the 0.05 m
  cell, and there the planar 0.25 m front at 60 s is 5–8 % shorter; it does
  not stop the sheet at 2 mm. The runs keep the no-slip ground and a 50 mm
  first cell, and the VOF runs leave out the heat exchange with the ground
  (#6; details on the wiki page
  [Air under the molasses](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Air-under-the-molasses)).
- **Fronts of a thin layer.** The fronts are the last columns 0.25 m and
  0.1 m deep. Molasses of 8 Pa s and less spreads below both depths
  in the wedge, so its fronts go back while the edge of the layer moves on,
  and a dilute layer at the bottom leaves through the outlet at 200 m (up to
  0.99 % of the volume by 600 s at 3.7 Pa s). For those runs the fronts hold
  only for the first seconds (see
  [thinner molasses](#the-real-tank-thinner-molasses)); a longer domain and a
  measure of the edge would be needed for the distance reached later.
- The vertical open boundary (`right`, `p_rgh = 0`) acts as a free overfall;
  fine for the supercritical dam-break front, not for subcritical outflow.
- Air-side convection/turbulence and radiation are not modelled in the VOF
  solver (the 1D column has them, see
  [Cooling over hours](#cooling-over-hours-1d-column)); density is
  independent of temperature.

## Data credits

The inputs of the cooling column (`cooling/weather.py`, `cooling/properties.py`)
come from the sources listed, with their licences, on the wiki page
[Cooling-column inputs](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Cooling-column-inputs#credits-and-licences).
The records whose values are in this repository:

- Air temperatures of 15 January 1919: *Boston Daily Globe*, 16 January 1919,
  p. 1, "The Weather". Relative humidity: U.S. Weather Bureau, *Monthly
  Weather Review* 47(1), January 1919, Table I. Works of the U.S. Government
  have no copyright protection (17 U.S.C. § 105); the newspaper was
  published in the United States before 1931 and is in the public domain.
- U.S. Climate Normals, as requested by NCEI: Palecki, Michael; Durre, Imke;
  Applequist, Scott; Arguez, Anthony; Lawrimore, Jay (2021). U.S. Climate
  Normals 2020: U.S. Hourly Climate Normals (1991-2020). Boston Logan
  International Airport, USW00014739. NOAA National Centers for Environmental
  Information. Dataset. https://doi.org/10.25921/e3zh-ag77. Accessed 2026-11-28.
- U.S. Climate Reference Network (ground temperatures), as requested by NCEI:
  Diamond, H. J., et al. (2013). U.S. Climate Reference Network after one
  decade of operations: status and assessment. *Bull. Amer. Meteor. Soc.*,
  94, 489–498, doi:10.1175/BAMS-D-12-00170.1; Bell, J. E., et al. (2013).
  U.S. Climate Reference Network soil moisture and temperature observations.
  *J. Hydrometeorol.*, 14, 977–988, doi:10.1175/JHM-D-12-0146.1.

The prior work of [the front speed and prior work](#the-real-tank-front-speed-and-prior-work)
(`post/prior_work.py`) and of the figure of the viscosity sources
(`cooling/viscosity_sources.py`): the speeds, radii, areas and viscosities of
Sharp, Kennedy & Rubinstein (2016) and Ward (2017) were read off their slides
and video by us. No image of theirs is copied; the figures are drawn from
these numbers. The sources are listed on the wiki pages
[Prior work on the flood](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Prior-work-on-the-flood#references)
and [Molasses properties](https://github.com/s-sasaki-earthsea-wizard/boston-molasses-foam/wiki/Molasses-properties#references),
and [above](#molasses-property-sources).

The photo of the aftermath on the [slides](lt-slides/README.md)
(`lt-slides/slides-jp/assets/images/molasses-flood-tank-scale.png`):
["Boston Molasses Flood Aftermath (original tank scale superimposed)"](https://commons.wikimedia.org/wiki/File:Boston_Molasses_Flood_Aftermath_(original_tank_scale_superimposed).png)
by Jacione, Wikimedia Commons,
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), unmodified. It
is a newspaper photograph of 1919 with the outline of the tank, estimated by
its author, drawn on it.

The runner of [the escape distance](#the-real-tank-escape-distance-16)
(`post/escape.py`):

- 50 m times at age 18 (means 7.40 s for men and 9.12 s for women, rounded to
  7.4 and 9.1 s and turned into speeds), and those at age 10: 出典：「令和7年度体力・運動能力調査」（スポーツ庁）、表-1-3
  (<https://www.mext.go.jp/sports/content/20261009-spt_kensport01-000052423_06.pdf>,
  report page
  <https://www.mext.go.jp/sports/b_menu/toukei/chousa04/tairyoku/kekka/k_detail/1421920_00015.htm>)
  （2026年12月14日に利用）. Used under the
  [terms of the MEXT website](https://www.mext.go.jp/b_menu/1351168.htm),
  which the Japan Sports Agency applies; numerical data are not subject to
  copyright under these terms.
- Reaction time under surprise, 1.5 s: Green, M. (2000). "How long does it
  take to stop?" Methodological analysis of driver perception-brake times.
  *Transportation Human Factors*, 2(3), 195–216, doi:10.1207/sthf0203_1.
- Reaction time of a sprint start, about 0.2 s: Tønnessen, E., Haugen, T. &
  Shalfawi, S. A. I. (2013). Reaction time aspects of elite sprinters in
  athletic world championships. *J. Strength Cond. Res.*, 27(4), 885–892,
  doi:10.1519/JSC.0b013e31826520c3.
- Brake reaction time of 2.5 s of the stopping sight distance: AASHTO,
  *A Policy on Geometric Design of Highways and Streets*, as applied in the
  Texas Department of Transportation *Roadway Design Manual*, 4.11.1.

## License

Copyright 2026 Syota Sasaki, except for the parts of others named below.

| Part | License |
|------|---------|
| Everything not listed below: `post/`, `cooling/`, `scripts/`, `make/`, `docker/`, `tests/`, … | [Apache-2.0](LICENSE) |
| The solver, `solver/interThermalFoam/` | [GPL-3.0-or-later](solver/interThermalFoam/COPYING) |
| The OpenFOAM dictionaries and fields in `case/`, `tank/` and `verification/rest-layer/` | [GPL-3.0-or-later](solver/interThermalFoam/COPYING) |
| Figures and animations: `docs/media/`, `lt-slides/slides-jp/assets/figures/` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| Text: this README, `lt-slides/README.md`, the text of the slides in `lt-slides/slides-jp/index.html` and the documents of the dataset in `zenodo/` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

- **The solver** is derived from interFoam of OpenFOAM v2312, copyright of the
  OpenFOAM Foundation and OpenCFD Ltd. (see the header of
  `interThermalFoam.C`), so it stays under the license of OpenFOAM.
- **The dictionaries** of `case/` are adapted from the tutorial
  `multiphase/interFoam/laminar/damBreak/damBreak` of OpenFOAM v2312, and
  those of `tank/` and `verification/rest-layer/` from `case/`. The tutorial
  files carry no license text of their own. They are part of OpenFOAM, whose
  source files state the GPL, version 3 or later, so the adapted files stay
  under it as well.
- **The dataset on Zenodo** is under CC BY 4.0, except the dictionaries in its
  archives, which are those of `case/` and `tank/` (GPL-3.0-or-later). The
  record holds a copy of the GPL.
- **Parts of others in `lt-slides/`** keep their own terms: reveal.js and its
  plugins, the fonts and the photo of the aftermath (CC BY-SA 4.0).
  [`lt-slides/NOTICE`](lt-slides/NOTICE) lists them, and the images that no
  license here covers (`title.jpg`, `icon_circle.png`, `qrcode.png`).
- **Third-party data** behind the figures and the inputs keep their own terms;
  see [Data credits](#data-credits).
