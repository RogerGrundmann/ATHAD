# ATHAD

**Atmosphere of the Earth in the Hadean Eon.**

<p align="center"><img src="https://raw.githubusercontent.com/RogerGrundmann/ATHAD/ATHAD/doc/ATHAD_cutaway.png?v=20261205" width="720" alt="ATHAD: a cutaway of the atmosphere"></p>

<p align="center"><sub>A wedge cut out of the planet: the two cut faces show the temperature of the steam atmosphere (1220 °C at the magma ocean, −88 °C at the top), the 647 K critical isotherm (cyan; below it water cannot be liquid), the overturning cells (white / green: the two senses of rotation of the meridional streamfunction) and the thin cloud deck at the top (thick white). The 293 km shell is exaggerated 6× in height. The outer surface is the cloudview colour: the condensate column above the ground, scaled between this file's 2nd and 98th percentile (so small differences look strong, and the three globes are not on one scale), mixed from a dark base -- here it means a thin column, not water -- toward white; a recipe, not radiative transfer. Iteration 1000 of a run with free temperature (<code>ATM_PROGNOSTIC_T=1</code>) and the coupled ground (<code>ATM_SFC_COUPLE=1</code>), 2026-12-05 -- not the default branch, which prescribes the profile, and not a converged climate. Drawn with <code>python/cutaway3d.py --cloudview --branch</code> in <a href="https://github.com/RogerGrundmann/ATHAD">ATHAD</a>.</sub></p>

**The Hadean family.** Three successive epochs of the early Earth, one model each, forked from one another with their full history so fixes cherry-pick in both directions:

| Model | Epoch | Atmosphere | Surface |
|---|---|---|---|
| **ATHAD** (this repo) | ~4.4 Ga, over the magma ocean | steam (H₂O-dominated), ~250 bar | molten or quenching rock, no topography |
| [ATHAD_COND](https://github.com/RogerGrundmann/ATHAD_COND) | after the steam rained out | CO₂-dominated, 27–100 bar | liquid sea at 230–250 °C |
| [ATHAD_PERID](https://github.com/RogerGrundmann/ATHAD_PERID) | after a peridotitic magma ocean solidified | CO₂-dominated, 5–20 bar | ocean at 20–150 °C |

<p align="center"><img src="https://raw.githubusercontent.com/RogerGrundmann/ATHAD/ATHAD/doc/family_phase.png?v=20261205b" width="900" alt="The three Hadean epochs on water's phase diagram"></p>

<p align="center"><sub>The three epochs on water's phase diagram: the equatorial column of each model (solid: water-vapour partial pressure; dashed: total pressure) against the IAPWS saturation and sublimation curves, pressure increasing downward. Filled marker: the ground; open marker: the lowest condensing level above it. Small dots on the coloured curves: height above the ground in that column, in km. Orange shading: where ATHAD's water-vapour partial pressure lies above saturation at its temperature, between the curve and its frost point -- at iteration 40 only near its top, so the right panel zooms into it (the rectangle on the main plot). ATHAD: iteration 40 of its run B0 of 2026-12-04, with free temperature (<code>ATM_PROGNOSTIC_T=1</code>, not yet its default) -- on its default, prescribed profile the latent heat is thrown away every iteration and the top 60 km sit 100-600 times supersaturated over ice, an artefact of the model. ATHAD_COND: iteration 500 of its run S4 of 2026-12-03 (rerun with <code>ATM_SAT_CLAMP_PHASE</code>, the default since that day), and ATHAD_PERID: iteration 1000 of its run T5 of 2026-12-02 -- both not on their default settings but on ATHAD_PERID's step-4 moist-physics settings (RK4 starting from what the moist step made, no vertical and no meridional smoothing of the water; T5 also with <code>ATM_RATE_SCALE=1</code>). Only ATHAD has an open marker: the two seas' ground rows are condensing themselves. The siblings' profiles are prescribed and ATHAD's is 40 iterations from its start -- not a converged climate. Grey, for comparison and computed here rather than by the models: today's Earth (US Standard Atmosphere) a pure-steam 1D runaway column (dry adiabat from 1500 K and 250 bar, then the saturation curve), and the 1D radiative-convective equilibrium the AGNI model (Nicholls et al. 2025) finds for ATHAD's surface and composition -- non-grey, clear sky, condensation switched off -- whose deep column is warmer than ATHAD's prescribed adiabat and which has no isothermal top. Times after the Moon-forming impact are literature ranges -- the magma ocean lasts ~1-2 million years in Zahnle et al. (2007) and ~30-500 million years once tidal heating is fed back (van Dijk et al. 2025) -- not set by the models, which all run with the 4.4-billion-year-old faint Sun. Drawn with <code>python/family_phase.py</code> in <a href="https://github.com/RogerGrundmann/ATHAD">ATHAD</a>.</sub></p>

**Why ATHAD's curve looks so different from its siblings'.** Read off the same equatorial columns as the figure
(ATHAD at iteration 500 of its default `run_1000` -- the figure shows its free-temperature run B0, which below ~230 km is the same dry adiabat -- ATHAD_COND at iteration 500 of `run_1000` as well -- its default run, not the S4
column in the figure -- where a number is quoted; the run logs print each level's phase).

*Where the column starts.* A sea in equilibrium with its air holds the vapour at the saturation pressure of its own
temperature, so ATHAD_COND and ATHAD_PERID start exactly on the liquid saturation curve. ATHAD's ground is a 1490 K magma
ocean, 2.3 times water's critical temperature of 647 K: there is no liquid phase and no saturation curve there, and the
column starts deep in the "above the critical temperature" field.

| | ground T | total p | water partial p | ground |
|---|---|---|---|---|
| ATHAD | 1490 K | 250 bar | ~200 bar (80 % of the molecules) | magma ocean |
| ATHAD_COND | 513 K | 60 bar | ~32 bar | 240 °C sea |
| ATHAD_PERID | 358 K | 12.5 bar | ~0.6 bar | 85 °C sea |

*How it climbs.* Nothing can condense in ATHAD below ~177 km: levels 0-29 are supercritical (down to 692 K), levels 30-34
superheated -- the vapour below its saturation pressure (625 K to 358 K, 179-225 km). The water fraction stays at 0.672 and
the column follows the dry adiabat, p ∝ T^5.3 (R/cp ≈ 0.19). The siblings follow a moist adiabat: as a saturated parcel
cools the excess condenses, so the partial pressure tracks the saturation curve by construction. The saturation curve falls
more steeply with temperature than a dry adiabat (slopes in ln p of ~7.8/T against 5.3/T at 500 K), so ATHAD's curve
approaches it from below as it cools -- at 625 K it is at 2.9 bar total against a saturation pressure of ~170 bar -- and first
meets it at level 35 (234.5 km, 300 K, 0.13 bar), the open marker. The siblings spend their whole column in the saturated
regime; ATHAD spends 230 km above or beside it and touches it only in its last ~60 km.

*Why it sits so far up and to the right.* 250 bar of 80 % water against 60 and 12.5 bar is 6 and 300 times the water vapour
pressure at the ground, and the curve has to span 1490 K to 221 K, where the siblings span 513 K and 358 K to 221 K. That is
also why the pure-steam column and AGNI's equilibrium run alongside it: they share its surface.

*The top, where ATHAD is wrong rather than just different.* All three trees end in the prescribed isothermal top at
`t_skin` ≈ 221 K, the vertical segment at the left of each curve. ATHAD's vapour fraction stays at 0.68 up there, so its
partial pressure lies far above the ice saturation curve:

| level | height | T | water partial p / ice saturation |
|---|---|---|---|
| 36 | 244 km | 241 K | 134 |
| 37 | 254 km | 221 K | 430 |
| 38 | 266 km | 221 K | 107 |
| 40 | 293 km | 221 K | 5.6 |

This is the supersaturation of README item 84 (CLAUDE.md, register row HAD-SUPERSAT): condensation heats these cells by
~60 K every iteration, `densities()` puts `t` back on the prescribed profile `max(t_skin, adiabat)` and throws that heat away,
and the cells are cold and supersaturated again at the next step. In the free-running column (`ATM_PROGNOSTIC_T=1`) the same
levels are 68 K warmer and at 92-112 % relative humidity. ATHAD_PERID's T5 column dries out at that temperature (vapour near
zero at 222 K, a cold trap); ATHAD_COND's default run is supersaturated at its top as well, 1.1-2.9 times over ice at 221-259 K; on ATHAD_PERID's
step-4 settings (run S4, the column in the figure) four of its six cold levels sit on their curve (liquid 1.003-1.004 at
277-292 K, ice 1.020 and 0.979 at 227 and 221 K), and two at 260 and 244 K first sat at ~0.4 of saturation while holding 21-24
g/kg of cloud and ice. That was two steps of SaturationAdjustment undoing each other -- the Newton loop evaporating to liquid
saturation, `clampAndFade` condensing it back against the ice curve -- and `ATM_SAT_CLAMP_PHASE` (default since 2026-12-03) repairs it:
in the rerun now in the figure those two levels sit at 1.02 and 1.09 times ice saturation (0.90 and 0.83 of liquid), holding 0 and
4 g/kg. The same settings on ATHAD empty its top (levels 36-38 hold no vapour), but that is
SaturationAdjustment's cold fade deleting the water, made permanent by the RK4 fix -- with `ATM_SAT_KEEP_COLD=1` the top keeps
its water and is 37-549 times supersaturated over ice again (CLAUDE.md, the 2026-12-03 port) -- so the default's top is not what the figure shows. The figure shows ATHAD with free temperature instead (run B0, 40 iterations, 2026-12-04): its levels 36-38 (244-266 km, 310-281 K) sit at 1.28, 1.15 and 1.05 times saturation and only the top two at 2.0 and 4.7 over ice; the numbers above are the default run's.

In short: physically, ATHAD's water meets liquid only 235 km up, because the ground is a 1500 K magma ocean and the column a
dry adiabat of supercritical, then superheated steam, while the siblings stand on a sea and start on, and climb along, the
saturation curve. As an artefact, the part of ATHAD's curve above the ice line at 221 K is the prescribed temperature profile
discarding the latent heat, not the atmosphere.

**Sister family:** the same ATOM numerics run the giant planets -- [ATJUP](https://github.com/RogerGrundmann/ATJUP), [ATSAT](https://github.com/RogerGrundmann/ATSAT), [ATURAN](https://github.com/RogerGrundmann/ATURAN), [ATNEPT](https://github.com/RogerGrundmann/ATNEPT).

**Comparable models:** [literature/](literature/README.md) compares the Hadean family with the published codes for
the same epochs -- 1D steam-atmosphere and magma-ocean models (PROTEUS, Lichtenberg et al.), 3D runaway-greenhouse and
steam-atmosphere GCMs (Generic PCM, ROCKE-3D) and the chemistry of the early atmosphere -- with links to each record.

An atmospheric general-circulation model of the Earth at ~4.4 Ga: a finite-difference
Navier–Stokes solver on a spherical shell with RK4 time integration and vertical
coordinate stretching, applied to a ~250 bar, water-vapour-dominated atmosphere over a
molten or quenching surface with no topography.

ATHAD is the atmosphere half of [ATOM_Precipitation](https://github.com/RogerGrundmann/ATOM_Precipitation)
(forked at `1e3f319`) re-based onto Hadean conditions. It keeps that model's turbulence
closures (k-ε, k-ω, k-ω SST), saturation adjustment, Zero/One/Two/Three-Category ice
schemes, moist convection and multi-layer radiation, and replaces everything that was
calibrated to a 1 bar, 288 K, N₂/O₂ Earth.

## Repository layout

```
atmosphere/   C++ source — the atmosphere model
cli/          Command-line interface source and config file
lib/          Shared utilities (arrays, geometry, …)
python/       Python bindings (Cython)
test/         Self-tests
tinyxml2/     Embedded TinyXML-2 XML parser
param.py      Parameter definitions (generates .inc, .pxi and .xml at compile time)
Makefile      Top-level build file
CLAUDE.md     Project constants, invariants and open risks
doc/          README figures
literature/   Models comparable to the Hadean family, with references
```

## Prerequisites

| Dependency | Notes |
|---|---|
| g++ ≥ 7 or clang++ ≥ 6 | C++17 required |
| OpenMP | Typically ships with the compiler |
| Cython, Python ≥ 3.6 | Only for the Python interface |

## Build

```bash
make had          # the CLI executable, cli/had
make all          # CLI + Python extension
```

## Run

```bash
cd python && OMP_NUM_THREADS=8 ../cli/had config_athad.xml
```

Output lands in `python/output_Hadean/` as ParaView `.vtk` slices and `.vts`
panoramas — the ATOM line's convention (`output_<name>/`, relative to the run
directory). Run from `cli/` instead and it writes `cli/output_Hadean/`; the
`<output_path>` entry in the config controls it either way.

## Configuration

`cli/config_athad.xml` is generated from `param.py` and carries every parameter with
its default and a description. You need only include the entries you want to change;
everything else falls back to the compiled default.

## Hadean conditions

Surface pressure 250 bar, surface temperature ≈ 1500 K, mean molar mass 21.43 g/mol,
R_mix = 387.9 J/(kg·K), surface density 43 kg/m³. Composition by mole fraction:
80 % H₂O, 10 % CO₂, 3 % N₂, and 1.4 % each of CH₄, NH₃, H₂, CO and SO₂. H₂O and CO₂
are prognostic; the rest are a fixed well-mixed background.

Full constants, the three model invariants, and the assumptions that are still open
are in [CLAUDE.md](CLAUDE.md).

## Status and limitations

Under construction. This section records what has actually been measured — including the measurements that did not work out — rather than what is intended. The numbered items other repositories cite as "ATHAD README item N" are in this section and the next, now in CLAUDE.md.

The full text is in [CLAUDE.md](CLAUDE.md).


## Scope: the anelastic continuity fix

Status: steps 1–7 are implemented and measured (items 16 and 17). Numbered items continue from *Status and limitations*.

The full text is in [CLAUDE.md](CLAUDE.md).



## Remaining work

The prescribed adiabat and the grey opacity are incompatible, and that is now the radiative question (item 73).

The full text is in [CLAUDE.md](CLAUDE.md).

