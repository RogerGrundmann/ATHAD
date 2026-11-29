# Literature: models comparable to the Hadean family

A literature check (2026-11-29) of the codes and studies that describe the same epochs as ATHAD, ATHAD_COND and
ATHAD_PERID: the steam atmosphere over the magma ocean, its condensation into an ocean, and the temperate ocean after
the CO₂ drawdown. Every entry below was looked up in this pass and carries a link to its record (journal, arXiv, ADS
or an institutional repository); the full texts were **not** read, so the one-line summaries come from abstracts and
summaries and should be checked against the paper before being cited. Entries marked *(not checked)* are standard
references named from memory and not looked up.

## The short answer

**No 3D general-circulation model of the steam-atmosphere / magma-ocean epoch itself was found.** The field describes
that epoch with 1D radiative-convective models coupled to interior models; the 3D GCMs that come closest start at the
runaway-greenhouse transition or after condensation. The nearest 3D work in the steam regime is a convection-resolving
study (Tan et al. 2021), not a GCM. So ATHAD's regime -- a 3D circulation in a ~250 bar, partly supercritical steam
column -- appears to be unusual. **That is a statement about what this search found, not a claim of novelty**: it
should be confirmed by a proper review before it goes into a README or a paper.

## 1D radiative-convective and coupled interior-atmosphere models (the steam / magma-ocean epoch: ATHAD)

| study / code | what it is | relation to the family |
|---|---|---|
| Zahnle, Kasting & Pollack (1988), *Icarus* -- [record](https://pure.psu.edu/en/publications/evolution-of-a-steam-atmosphere-during-earths-accretion/) | steam atmosphere over a magma ocean during Earth's accretion; the steam rains out once accretional heating falls below the runaway limit | the physical sequence ATHAD -> ATHAD_COND |
| Abe & Matsui (1985-88) *(not checked)*; Kasting (1988), *Icarus* *(not checked)* | classic steam-atmosphere and runaway-greenhouse radiative-convective models | origin of the ~280-310 W/m² outgoing-radiation limit used in this repo |
| Goldblatt, Robinson, Zahnle & Crisp (2013), *Nature Geoscience* 6, 661 -- [doi:10.1038/ngeo1892](https://www.nature.com/articles/ngeo1892) | line-by-line radiative transfer: the runaway outgoing-radiation limit is **282 W/m²** (absorbed solar 286 W/m² after the 2014 corrigendum) | the non-grey benchmark for ATHAD's grey radiation; item 73's incompatibility is exactly what a grey scheme cannot settle |
| Hamano, Abe & Genda (2013), *Nature* 497, 607 -- [doi:10.1038/nature12163](https://ideas.repec.org/a/nat/nature/v497y2013i7451d10.1038_nature12163.html) | two types of rocky planet: type I (Earth) solidifies its magma ocean in ~Myr and keeps its water; type II stays molten up to ~100 Myr and dries out | sets how long the ATHAD epoch lasts |
| Lichtenberg et al. (2021), *JGR Planets* 126, e2020JE006711 -- [arXiv:2101.10991](https://arxiv.org/abs/2101.10991) | vertically resolved mantle + radiative-convective atmosphere, seven single-absorber cases (H₂, H₂O, CO₂, CH₄, CO, O₂, N₂) | the 1D counterpart of ATHAD's column, with non-grey radiation and an evolving interior |
| **PROTEUS** (Lichtenberg et al. 2021; Nicholls et al. 2024) -- see the citing papers e.g. [arXiv:2412.11987](https://arxiv.org/html/2412.11987v1) | open, modular 1D interior-atmosphere framework: SPIDER (later Aragog/Zalmoxis) interior, AGNI radiative-convective atmosphere, equilibrium outgassing of C-H-N-O-S | the most direct open-source counterpart of the ATHAD chain; 1D. The atmosphere module JANUS named in an earlier note was **not** found in this search |
| Krissansen-Totton, Fortney, Nimmo & Wogan (2021), *AGU Advances* -- [arXiv:2104.06463](https://web3.arxiv.org/pdf/2104.06463) | coupled thermal-geochemical-climate evolution from the magma ocean on; the magma ocean lasts a few Myr and the steam-to-ocean transition comes at ~10⁶ yr | a timeline to hold the family's epochs against |
| van Dijk, Nicholls & Lichtenberg (2025, under review) -- [arXiv:2511.00952](https://arxiv.org/abs/2511.00952) | PROTEUS with tidal heating from the young Moon: **magma-ocean lifetimes of ~30 to ~500 Myr**, depending on interior redox; weak tides raise H₂S and NH₃ and deplete CO | **bears directly on the family's timeline -- see the note at the end** |
| CHILI intercomparison (Lichtenberg + 25 co-authors, *PSJ* 2026) -- [arXiv:2511.16142](https://arxiv.org/abs/2511.16142) | the CUISINES intercomparison protocol for magma-ocean models, with Earth and Venus test cases | the community benchmark a coupled ATHAD configuration could be run against |

## 3D models (the circulation: closest in method to the whole family)

| study / code | what it is | relation to the family |
|---|---|---|
| **Generic PCM** (formerly LMD Generic) -- Leconte et al. (2013), *Nature* 504, 268 -- [doi:10.1038/nature12827](https://dx.doi.org/10.1038/nature12827) | first 3D runaway-greenhouse study: the threshold is **~375 W/m²**, above the 1D value, because the Hadley circulation's dry subsiding regions radiate | the 3D counterpart of the outgoing-radiation limit; ATHAD's cells sit in exactly this argument |
| Generic PCM -- Turbet et al. (2021), *Nature* 598, 276 -- [doi:10.1038/s41586-021-03873-w](https://ideas.repec.org/a/nat/nature/v598y2021i7880d10.1038_s41586-021-03873-w.html), [arXiv:2110.08801](https://www.arxiv.org/abs/2110.08801) | 3D steam atmospheres of early Venus and Earth: night-side clouds keep Venus from condensing; Earth's oceans could form thanks to the faint young Sun; a second, "steam Earth" state exists | the closest 3D study to the ATHAD -> ATHAD_COND condensation |
| Generic PCM -- Chaverot, Bolmont & Turbet (2023), *A&A* 680, A103 -- [arXiv:2309.05449](https://arxiv.org/pdf/2309.05449) | first exploration of the runaway transition with a 3D GCM: temperate state -> dry transition -> hot stable post-runaway state (slab ocean, no ocean heat transport) | the nearest 3D model of a steam atmosphere; its post-runaway state is the ATHAD regime seen from the other side |
| Tan, Lefèvre & Pierrehumbert (2021), *ApJL* 923, L15 -- [doi:10.3847/2041-8213/ac3e69](https://iopscience.iop.org/article/10.3847/2041-8213/ac3e69), [arXiv:2111.15265](https://arxiv.org/abs/2111.15265) | 3D convection-resolving model of pure-steam atmospheres: an upper condensing region dominated by gravity waves over a lower non-condensing region with convective overturning cells | the same vertical split as ATHAD (thin condensing top over a non-condensing column); not a GCM |
| **ROCKE-3D** (NASA GISS, from ModelE2) -- Way et al. (2017), *ApJS* 231, 12 -- [ADS](https://ui.adsabs.harvard.edu/abs/2017ApJS..231...12W/abstract) | 3D GCM for rocky planets, used for paleo-Venus (Way et al. 2016) and early Earth | a benchmark for ATHAD_PERID's temperate ocean |
| CAM3 / **ExoCAM** -- Wolf & Toon (2013), *Astrobiology* -- [record](https://experts.colorado.edu/display/pubid_33231) | Archean climate under the faint young Sun; origin of ExoCAM's radiative transfer | later than the Hadean; a check for ATHAD_PERID |

## Composition and chemistry (what sets the trace gases)

| study | what it is | relation to the family |
|---|---|---|
| Zahnle et al. (2007), *Space Sci. Rev.* 129, 35 -- [PDF](https://sseh.uchicago.edu/doc/Zahnle2007.pdf) | "Emergence of a habitable planet": silicate atmosphere ~1 kyr, magma ocean frozen at the surface in ~2 Myr (tidal heating important), then ~100 bar CO₂ at ~500 K, habitable after 10-20 Myr only if CO₂ subducts efficiently -- otherwise ~500 K for many tens of Myr | the source of the family-phase figure's time labels |
| Zahnle, Lupu, Catling & Wogan (2020), *PSJ* -- [arXiv:2001.00095](https://arxiv.org/abs/2001.00095) | reduced (H₂-CH₄) atmospheres generated by impacts after the Moon-forming one, evolving photochemically over up to tens of Myr | the origin story for the family's CH₄, NH₃, H₂, CO background |
| Wogan et al. (2023) -- [arXiv:2307.09761](https://ar5iv.labs.arxiv.org/html/2307.09761) | follow-up with explicit kinetics and climate for post-impact atmospheres | same |
| Atmos, VULCAN, Photochem *(not checked)* | 1D photochemistry codes | what a source / sink for the frozen trace gases would come from |

## What this means for the family

1. **Radiation.** Goldblatt et al. (282 W/m², line-by-line) and Leconte et al. (~375 W/m², 3D) bracket the number
   this repo has been comparing its outgoing radiation against. Both are non-grey; ATHAD's grey scheme cannot
   represent the window regions that set them (CLAUDE.md "Assumptions").
2. **Circulation.** The Generic PCM papers are the natural 3D benchmark for ATHAD_COND and ATHAD_PERID: cloud
   placement, outgoing radiation and the Hadley cells over a hot ocean.
3. **Benchmarking.** CHILI defines Earth and Venus magma-ocean test cases; PROTEUS is open source. Running ATHAD's
   column assumptions against either is the cheapest external check available.

## The family-phase figure's time labels

The figure's labels are ranges, widened on 2026-11-29 after this check: ATHAD_COND "~1 to ~500 million years later"
and ATHAD_PERID "~10 to several hundred million years later". The low end follows Zahnle et al. (2007) and
Krissansen-Totton et al. (2021) (magma ocean ~1-2 Myr, CO₂ drawdown over ~10 Myr or more); the high end follows
**van Dijk, Nicholls & Lichtenberg (2025, under review), who find magma-ocean lifetimes of ~30-500 Myr once tidal
heating is fed back**. The models set none of these times -- all three run with the 4.4-billion-year-old faint Sun.
