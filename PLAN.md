# ExoGen: process-based planetary map generator

Project plan, revision 0.1, 2026-10-10. Working title taken from the folder name. Scope widened on 2026-11-10 (the user): section 0, principle 17, sections 4.13 to 4.18 and Phases 5F, 6, 6R and 6G. Hosts that are not stars, stars late in life and several hosts at once were added on 2026-12-26 (the user): section 4.18 and Phase 6R. The sources named in those parts are starting points recalled from the literature, and each phase opens with its own research.

This document is the design baseline. It records what the software is, what it is not, the physical models each stage uses, how the stages fit together, how correctness will be checked, and the order in which it will be built. Numbers quoted in the model sections are starting values recalled from the literature. Every one of them is re-checked against the cited source during Phase 0 before it is coded.

---

## 0. Purpose and scope

ExoGen is a desktop application and command-line tool that generates full-planet texture sets for the planets and moons that gravity has rounded: solid surfaces from airless moons to magma worlds and, where the air over a surface deepens until it hides it, the cloud decks of hycean worlds, sub-Neptunes and giants, with their rings. Surfaces are produced by simulating the processes that shape real planets, scaled to the body's size, composition, thermal state, atmosphere and orbital environment. The outputs are full-planet maps, equirectangular (plate carrée) or cube maps, at up to 16k: albedo, height, roughness, specular, plus masks and auxiliary layers, with a globe preview.

The defining design choice: terrain and albedo come from a sequence of physical processes acting over simulated time on a layered global field. Noise seeds initial conditions, perturbs the fields the processes read, and warps and varies the shapes and colours they leave, but it never decides on its own where a feature is or what a surface is made of. This is what separates the result from a noise field.

The scope was widened on 2026-11-10 (the user). The project began as a generator of terrestrial surfaces. Its processes change by degrees with their inputs and switch nowhere, so the classes it left out were bounds it did not need: molten rock is one more liquid a surface can hold, a giant is the far end of a deepening atmosphere, a ring is a radial profile under one law (principle 17). The scope now runs from a moon a few hundred kilometres across to a giant at the edge of burning its deuterium, some 11 to 16 Jupiter masses by its composition. It stops where a shape cannot be derived (irregular bodies) and where a body burns its own fuel (brown dwarfs and stars). The terrestrial phases keep their order, and the new classes are built after them (section 10).

### Target output set

| Map | Encoding | Notes |
|---|---|---|
| Albedo | Linear reflectance, EXR float16; sRGB PNG 8/16-bit convenience copy | Equal-energy illuminant. Star colour belongs in the renderer. |
| Height | EXR float32, metres relative to a datum (mean radius or sea level) | Also 16-bit PNG normalised, with min/max in metadata |
| Roughness | 8/16-bit grey, GGX perceptual roughness | |
| Specular | 8-bit grey F0 | Water 0.02, ice 0.018, rock 0.04 |
| Normal | 8/16-bit tangent space | Gradients computed on the sphere, not on the image |
| Masks | 8-bit | Ocean, ice, snow, cloud, lava, dust, vegetation |
| Cloud | One map set per cloud class: optical depth, base and top height; cloud type ID; optional composite, shadow bake, sequences | From the weather and cloud stage. Classes in section 4.7 |
| Atmosphere | Sidecar parameters and a profile table by height | Derived scattering and aerosol parameters and the column's profile (section 4.13) for the renderer's own atmosphere. No maps |
| Unit ID | 16-bit integer | Geological unit per pixel, with a legend in the sidecar |
| Auxiliary | float | Temperature, precipitation, surface age, crust age, slope, wind, heat flow, the heat-producing elements |
| Emissive | Linear radiance, EXR float | The surface's own light, or the visible deck's, where it stands above some 800 K: magma seas, lava lakes, fresh flows, a young or hot giant's deck (sections 4.15 and 4.16) |
| Rings | A radial strip one pixel high: optical depth (linear EXR float32), colour, dust share | Radii and plane in the sidecar (section 4.17) |
| Figure | Sidecar | The equilibrium figure's three semi-axes; the maps are drawn on it (section 4.14) |
| Sequence | Any of the above at a list of epochs | Formation sequence for animation; CLI batch |
| Sidecar | JSON | All parameters, derived values, seeds, software version, legend, epoch |

Every map in either layout: equirectangular, single-file to 16384 x 8192 and tiled to 32768 x 16384; or a cube map, standard or equi-angular, faces to 8192 (section 4.13).

### Non-goals

- 3D terrain meshes, flyover rendering or an in-app renderer beyond the preview globe. An equilibrium figure (section 4.14) is three semi-axes in the sidecar, not a mesh.
- Irregular bodies (the user, 2026-11-10): Proteus, Hyperion, contact binaries. Their shape is a record of the impacts that broke and carved them and cannot be derived; their gravity does not point to their centre, their craters form by the strength and porosity of the target, most of their ejecta escapes and some of them tumble. Most stages would need a revisit: a future vision. Whether a body rounded itself is derived (section 4.14); one that would not have is allowed with a warning and generated as a sphere.
- Bodies that burn their own fuel: brown dwarfs and stars. No fixed mass draws the line: the share of its deuterium a body has burned by its age is derived from its mass and composition (section 4.16), and the plausibility warning comes by degrees with it and says what the model then lacks. Such a body is allowed, as any implausible input is; it is not a target, with no preset and no gate. As the host of a world it is in scope (section 4.18).
- Carbon planets and other exotic mineralogy (the user, 2026-11-10): crusts of graphite and carbides need chemistry and measured spectra the material system does not hold. A user may supply the materials (section 1, exotic chemistry colours); the program does not invent them.
- A general circulation model or a mantle convection model. Reduced models are used wherever they produce the right morphology.
- Civilisation features.
- Resource and ore maps (the user, 2026-11-20): ore belts at arcs, ridges and collisions, banded iron, hydrocarbons, heavy-mineral sands, metals delivered by impacts. No law turns the model's fields into their grade or their place: they are empirical associations with fluid chemistry, a biosphere or an oxygen history the model does not hold, and a map of them would be a stated rule presented as a derived one. A designer places their own resources, in plausible places and amounts, from the context the model does derive (section 4.13).
- Atmospheric maps. Haze and background aerosol are properties of the atmosphere, not layers that vary across the surface. They are described by derived parameters and a profile by height in the sidecar (section 4.13) for the renderer's own scattering term. The scattering toggle on the globe is a preview, and nothing in the export depends on it.
- Browser deployment.

---

## 1. Assessment of the concept

### What works

1. **Process pipeline instead of a noise stack.** Real surfaces are the product of a small number of dominant processes with known scaling laws: impact cratering, tectonics, volcanism, erosion, volatile transport and weathering. Each is well documented. Simulating them in order, over time, is the only route to the "ancient highlands next to young plains" look that noise cannot produce.

2. **Derived parameters with unlock.** A physical derivation graph gives coherence: star and orbit give temperature, temperature and inventory give phase states, heat budget gives tectonic regime, atmosphere gives crater cut-off and weathering. Letting the user override any node gives control without losing the chain downstream. This is the right model and section 3.3 specifies it.

3. **Scale laws as a first-class requirement.** Crater morphology transitions, maximum relief, ejecta range and rift widths all scale with gravity, target strength and body size in known ways. Building the validation suite around published scaling data (section 6) is what will make a 1,500 km moon look different from a 6,000 km planet rather than just smaller.

4. **Composition-based colour.** Assigning each cell a mixture of real materials with measured reflectance spectra, then integrating to RGB, gives correct colours for free and makes "atmosphere changes surface colour" a weathering process rather than a tint.

5. **Signature features as outcomes, not decorations.** The Tharsis to Valles Marineris chain, lunar maria filling the thin-crust basins, Hellas with a bright dusty floor, Titan's dark equatorial dune belt and Pluto's dark equatorial tholin band are each the consequence of one process acting on the output of another. Section 5 lists the chain for each reference body and the pipeline is designed so that those chains run naturally.

### What needs reframing

1. **"Photorealistic on any computer."** Fidelity costs memory and time. The design sets a hardware floor (4 cores, 8 GB RAM, any Vulkan/DX12/Metal GPU optional) and separates simulation resolution from export resolution. Simulation runs at 2k to 8k equivalent; export to 16k is a conditioned detail pass, tiled. Everything has a CPU path. See section 9.

2. **Tectonics and climate fidelity.** Full mantle convection and a GCM are out of reach and unnecessary. A kinematic plate model (plates as rigid caps with Euler poles, boundaries classified by relative motion, crust tracked with age and type) reproduces mountain belts, arcs, rifts, seafloor age-depth and hotspot chains. A two-dimensional energy-balance climate model with parametrised circulation reproduces Hadley cell width, deserts at the right latitudes, rain shadows, polar and hemispherical ice, and gives a time-averaged wind field for dust. A two-layer shallow-water model on the sphere supplies the weather snapshot that clouds are built from: cyclones, fronts, jets, superrotation and the substellar cloud of locked worlds emerge from it rather than being drawn. All three are stated plainly in the UI as reduced models.

3. **Vegetation.** Plausible at the biome level: temperature and precipitation give a Köppen-type class, each class has a coverage and a pigment reflectance. That is what Earth looks like from orbit. Anything finer is out of scope. It stays a late phase because it depends on the climate stage being good.

4. **Parameter space consistency.** Much of the parameter space is physically inconsistent (nitrogen seas at 300 K, a 90 bar atmosphere on a 0.1 g body). The plausibility checker warns and explains. It never blocks. Users will deliberately make inconsistent worlds and that is their call.

5. **Exotic chemistry colours.** Only a handful of surface colouring mechanisms are understood well enough to model: iron oxidation, tholin deposition, sulfur allotropes and SO2 frost, salts and evaporites, space weathering, volatile frosts. For atmospheres outside those regimes the user supplies colour rules through the material system rather than the software inventing chemistry.

6. **"Nothing like this exists."** Mostly true for the combination, but there is prior art to learn from and it is listed so we do not reinvent it: tectonics.js and PlaTec (kinematic plates), WorldEngine (plates plus simple climate), Songs of the Eons (plates and climate for worldbuilding), Cortial et al. 2019 "Procedural Tectonic Planets" (the closest academic precedent for the plate stage), FastScape (fast fluvial erosion), SpaceEngine (noise-based, closed). None of them combine process-based cratering with scaling validation, multiple body classes, volatile chemistry and studio outputs. That gap is the product.

7. **Terminology.** The maps you called "equatorial" are equirectangular. The document uses that word throughout. Height, roughness and specular are the inputs to a physically based renderer, and the photorealism of the final image depends on that renderer as well. We document the intended shading model so the maps are used as designed.

---

## 2. Design principles

The numbers are stable: the code, the audit (docs/audit-principles.md) and the phase reports cite them.

1. Every surface feature has a cause in the pipeline. A feature no process explains does not go in.
2. Every physical parameter has a derivation, a unit and a reference, and the UI shows all three.
3. Derived by default, overridable per node, with artistic multipliers on top, so that creative control never breaks the derivation chain.
4. Simulate on a sphere. No equirectangular artefacts in simulation; projection happens at export.
5. Resolution-independent processes: the same seed and parameters give the same world at any resolution, with more detail at higher resolution.
6. Deterministic: seed, parameters and version reproduce the output bit for bit on the CPU path.
7. Each process is a stage with declared inputs and outputs. Stages cache; changing a late parameter does not re-run early stages.
8. Validation against real bodies is part of the test suite, not a one-time exercise.
9. UI copy is technical, unit-labelled and free of adjectives.
10. The simulated history is an output: any epoch can be previewed, rendered or exported as a sequence.
11. Emergent, never pinned. A reference body is matched through its inputs, its physics and documented calibrations. No preset pins a derived node, and no formula is shaped to one body's outcome.
12. Fidelity at every stage. Each process gives an organic, blended result when it runs: no analytic outline, no one-cell contact, no single-scale repetition, variation inside every unit and a named process at every edge. The shape comes from the process's coupling to the structured substrate (a flood embays the relief it meets) and from variation in the physical fields it reads; what a process cannot carry, principle 16's noise realises.
13. Transitions are terrain. Where two terrains meet, the younger one's process makes the ground between them, acting at part strength or on part of the ground (craters softened by degrees, interfingered lobes, a tapering mantle), never a ramp blending the two. Its width is the process's own, in metres, not grid cells; a contact is sharp only where its process makes it so (a fault, a flow front, a shoreline, a crater rim).
14. Features from fields. Where a feature is, when it forms, its size and its form are read from physical fields at its place and time (stress, lid thickness, heat flow, slope, age, deposit thickness). An event such as an impact or an eruption is an object with no fixed shape, so a new seed gives a new world, not the same parts rearranged. Noise may perturb the fields, never stand in for them.
15. In-between worlds are the program's purpose. Calibrating on a real body fixes a process's constant, never that body's outcome, so a body between two references gets a surface between theirs. A class of feature appears or disappears only where a named physical threshold is crossed, by degrees where the physics is gradual; a rule only one reference body triggers is reported, and the validation suite carries bodies interpolated between the references.
16. Physics places, noise realises. Physics decides what is where and why: the placement, organisation, timing, size and materials of features and units, and the large-scale structure they make. Noise carries that to a realistic surface at every scale, the global look included, always modulated by a physical field (a unit's age, a deposit's density, the crust's composition) so that it follows each world's own history. It takes over where the physics has gone as far as it usefully can, and never decides alone where a feature is or what it is made of. It runs as one pass over every body once their looks from their processes are final: Phase 6N (the user, 2026-10-16 to 2026-10-30).
17. One model from a moon to a giant. No class of body is a branch in the code: a magma sea is the liquid where rock melts, a giant a body whose air hides its ground (the ground weighed by the optical depth above it), a ring a point on one law of optical depth, grain and composition against radius. The scope ends only where the physics changes kind (a body that burns its own fuel) or a shape cannot be derived (a body shaped by the impacts that broke it). A stage whose result nothing can show may be skipped, and only by the measure that hides it.

---

## 3. Architecture

### 3.1 Modules

```
exogen-core      Simulation engine library. No UI dependency. CPU path mandatory, GPU path optional.
  params/        Parameter graph: definitions, derivations, lock state, plausibility rules
  grid/          Cubesphere at any resolution; Fibonacci point set and spherical Voronoi for plates; neighbour tables; resampling; projection
  fields/        Layered field storage, tiling, caching, hashing
  stages/        One module per process (section 4)
  materials/     Spectral end-members, mixing, colour integration
  export/        EXR, PNG, TIFF, cube map, sidecar
  validate/      Scaling tests, statistical tests, reference presets
exogen-cli       Headless: render, render a sequence of epochs, derive, validate, preset management, batch
exogen-app       Desktop UI (parameter panels, preview, globe, pipeline control)
exogen-py        Optional thin bindings for analysis notebooks. Not a production path.
```

The engine is a library first. The GUI and CLI are thin clients. Studios will want the CLI for batch and farm use regardless.

### 3.2 Data model

**Grids.** Two grids, each used where it fits.

- *Cubesphere* for everything that touches the surface at resolution: cratering, erosion, deposition, materials, detail synthesis. Six faces with the equiangular mapping (cell area ratio about 1.3 centre to corner). Face size F gives an equirectangular-equivalent width of about 4F. Neighbour lookup across edges and corners via precomputed tables. GPU friendly: six 2D textures.
- *Coarse spherical point set* (Fibonacci sphere, 10k to 100k points) with its spherical Voronoi tessellation, for plate tectonics only: plates are regions and crust is advected as points, which a point set handles without remeshing. Rasterised to the cubesphere by spherical interpolation at each loop step. The climate, weather and thermal models run on coarse cubespheres (F=64 to 256) with the same grid code as the surface (ADR 0001).

Equirectangular is an export projection only. Poles are oversampled on export, which is harmless. Gradients for normals and slopes are computed on the cubesphere.

**Layered fields** (per cubesphere cell). This is what lets processes interact correctly.

| Layer | Type | Purpose |
|---|---|---|
| bedrock | f32 m | Solid surface elevation |
| regolith | f32 m | Loose material thickness: impact gardening, weathering products, sediment |
| dust | f32 m | Fine mobile deposit (aeolian) |
| ice | f32 m | Surface volatile ice: caps, glaciers, frost |
| liquid | f32 m | Standing liquid level above bedrock (seas, lakes) |
| crust_thickness | f32 km | Drives isostatic elevation |
| crust_type | u8 | Continental, oceanic, primary, resurfaced |
| crust_age | f32 Myr | Formation age |
| surface_age | f32 Myr | Time since last resurfacing: controls crater density, maturity |
| composition | 8 x f16 | Fractions of bedrock and deposit end-members |
| maturity | f16 | Space weathering or chemical weathering state |
| unit_id | u16 | Geological unit label |
| wind, temp, precip | coarse | From climate, interpolated |

Output height = bedrock + regolith + dust + ice, with the liquid surface optionally included. Masks derive from layer thickness. Memory at F=2048 (8k equivalent, 25M cells) is about 100 MB per f32 layer, so the full set is 1 to 2 GB. F=1024 is the default simulation size.

### 3.3 Parameter graph

Every parameter is a node with: id, group, unit, type, range, documentation string with reference, a derivation function over upstream nodes (or none for root inputs), and a lock state.

Lock states:

- **Derived.** Value computed from upstream. Shown dimmed with a lock glyph and the derivation inputs on hover. Default for every non-root node.
- **Set.** User value. Shown in full contrast with an "override" marker and a "reset to derived" action. Downstream nodes continue to derive from the set value.

On top of the physical nodes sit **multipliers**: artistic controls that scale a derived quantity without unlocking it (crater density x, erosion intensity x, volcanic output x, dust cover x, relief x). They default to 1 and are always available. This two-tier scheme gives artists "more craters" without asking them to pick an impact flux and a retention age.

Expert mode reveals internal nodes that are otherwise hidden: production function slope, diffusivity, lithosphere yield stress, stream power constants, plate count, and so on.

Plausibility rules are predicates over nodes with a severity and an explanation string. Examples: liquid nitrogen requested but surface temperature exceeds 77 K at 1 bar; atmosphere unlikely to be retained (Jeans escape parameter below 6 for the main gas); tidal locking time below body age but rotation set unlocked; requested relief exceeds the crustal strength limit. Warnings appear in a panel and against the parameter.

Seeds follow the same rule. One master seed derives a sub-seed per stage. Any sub-seed can be set, so the user can re-roll craters without changing continents.

**History curves.** A few root inputs can vary over simulated time: stellar luminosity (derived from stellar mass and age by default), orbital eccentricity (and so tidal heating), atmospheric surface pressure, volatile inventory, and the impact flux. Each is a piecewise-linear curve over time with a constant or derived default. The coarse loop samples them at every step. This is how an early thick, wet atmosphere that thins to the present one produces valley networks that are later cratered and dust-covered, and how a moon whose eccentricity was pumped and then damped shows a tectonic episode frozen under younger craters.

### 3.4 Pipeline and time model

The pipeline has a coarse forward loop and a high-resolution finishing pass.

**Coarse forward loop** at F=256 to 512 over the body's age (default 4.5 Gyr) in N steps (default 90 steps of 50 Myr). Each step, in order:

1. Sample the history curves for this step. Interior and heat budget update (radiogenic decay, tidal heating from the eccentricity history, secular cooling).
2. Tectonics step (regime-dependent: plates, contraction, loading, ice-shell stress).
3. Volcanism step (events sampled from the magma budget, flows filled by topography).
4. Large impacts for this interval (craters above a size threshold, flux declining with time).
5. Climate update every k steps, if there is an atmosphere.
6. Coarse erosion and deposition step.
7. Bookkeeping: ages, unit labels, composition. Keyframe written.

**Finishing pass** at full simulation resolution (F=1024 default):

1. Resample coarse state.
2. Emplace the small-crater population statistically: ages sampled from the flux history and the per-cell surface age, each crater pre-degraded for its age (section 4.5).
3. Erosion refinement: a bounded number of iterations with intensity from the recent erosion rate field.
4. Aeolian deposit equilibrium, weathering, materials, colour. Weather model and cloud layers at the output epoch (section 4.7).
5. Detail synthesis to export resolution, tiled (section 4.11).
6. Export.

The split keeps the expensive processes at coarse resolution where their interactions matter, and the resolution-dependent processes at full resolution where their statistics matter.

**Where the split falls.** A crater, flow or fault is simulated inside the loop when it spans at least about eight loop cells; below that it is emplaced in the finishing pass. The loop resolution is therefore a quality dial, not an accuracy ceiling. At F=256 on a Mars-sized body the loop cell is about 21 km, so craters above roughly 170 km are simulated and everything smaller is replayed. At F=1024 the cell is about 5 km and craters above about 40 km are simulated. The dial trades time for the size of the truly simulated population. The replay uses the same rate fields the loop produced, so the two populations degrade consistently.

**The finishing pass is an age-ordered replay.** Every sub-threshold feature (small craters, scarps, flows, cones, dune fields) carries a formation age. The pass emplaces them oldest first, so superposition and cross-cutting come out right: a younger crater's ejecta buries an older rim, a scarp cuts the craters older than it and is buried by flows younger than it. Each feature is degraded by the process history of its cell since its own age (section 4.5) and warped by the deformation accumulated since then. It is a replay of the same history at higher resolution, with integrated rates in place of iterated time steps.

**Timeline and epochs.** The loop keeps a keyframe of its state at every step. The preview has a time scrubber: each keyframe gets a cheap finishing pass at preview resolution on demand, a few seconds, cached. This gives a scrubbable evolution of the body at 1k including the small-crater population and colour. An **output epoch** parameter sets which keyframe the full-resolution finishing pass starts from, so any past state can be exported at full quality for the cost of one normal render. The CLI exports sequences of epochs. What is not offered is live scrubbing at export resolution; the finishing pass is minutes, not frames.

Each stage declares its inputs. Results are cached keyed by the hash of the upstream parameter set and seeds, so tweaking the material palette does not re-run tectonics.

### 3.5 Project files and determinism

Project file: TOML. Sections for parameters with lock states, multipliers, seeds, output settings, preset lineage and the software version that wrote it. Presets are project files.

Determinism: the CPU path is bit-exact for a given version. The GPU path is visually identical but not guaranteed bit-exact across vendors. The sidecar records which path produced each map.

---

## 4. Physical models by stage

### 4.0 Body and environment derivation

Root inputs: star (mass or spectral type, luminosity, age), orbit (semi-major axis, eccentricity), parent planet if the body is a moon (mass, distance), body (radius and mass, or radius and density), rotation (period, obliquity, or locked), atmosphere (surface pressure, composition by volume), volatile inventory (mass of H2O, CO2, CH4, N2, NH3, SO2 available at the surface), age. From Phases 6R and 6G also its moons (the mass and orbit of each, where one satellite stands today), its ring (mass, source, age) and its envelope (hydrogen and helium by mass, or derived from mass and radius); and from Phase 6R a host that is not a star, or none.

Derived nodes and their basis:

| Node | Basis |
|---|---|
| Surface gravity, escape velocity | g = GM/R², v_esc = sqrt(2GM/R) |
| Bulk composition (core, mantle, ice mass fractions) | Fit of (M, R) to three-layer mass-radius relations (Zeng et al. 2016, Fortney et al. 2007). Mercury 5.43, Earth 5.51, Mars 3.93, Io 3.53, Europa 3.01, Ganymede 1.94, Titan 1.88, Pluto 1.85 g/cm³ as anchors |
| Composition class | Rock-iron, rock, rock-ice, ice-dominated, from ice fraction and surface temperature |
| Equilibrium temperature | T_eq⁴ = L(1 - A_B) / (16 π σ a²) full redistribution; substellar T = √2 T_eq without redistribution |
| Greenhouse offset | Grey radiative equilibrium T_s⁴ = T_eq⁴ (1 + 3τ/4) with τ from column mass and per-gas opacity (CO2, H2O, CH4, N2 collision-induced). Calibrated on Earth (+33 K), Mars (+5 K), Venus (+500 K), Titan (net +3 K with anti-greenhouse) |
| Tidal heating | Ė = (21/2)(k₂/Q) G M_p² R⁵ n e² / a⁶ (Peale, Cassen and Reynolds 1979); k₂/Q from composition and the presence of an internal ocean |
| Tidal locking time vs age | t_lock ≈ ω a⁶ I Q / (3 G M_p² k₂ R⁵) (Gladman et al. 1996); locked if t_lock < age |
| Radiogenic heat | Rock mass fraction x chondritic heat production decaying with age |
| Surface heat flow | Radiogenic + tidal + secular cooling, per unit area. Earth 0.087 W/m², Io about 2 W/m² |
| Lithosphere and elastic thickness | Conductive thermal thickness from heat flow; elastic thickness from the 600 to 750 K isotherm for rock, 150 K-scaled for ice |
| Tectonic regime | Mobile lid, episodic lid, stagnant lid, ice shell over ocean, ice shell over rock, from heat flow, lithosphere strength, surface water and composition |
| Maximum sustainable relief | Crustal strength over (ρ g), temperature-weakened; Earth about 9 km, Mars about 22 km, Venus 11 km. For ice, relaxation-limited rather than strength-limited |
| Volatile phase states | Vapour pressure curves and triple points per species at (T_s, P_s): H2O 273 K / 612 Pa, CO2 216.6 K / 518 kPa, CH4 90.7 K / 11.7 kPa, N2 63.1 K / 12.5 kPa, NH3 195.4 K / 6.1 kPa. Liquid exists only above the triple-point pressure. Ammonia-water eutectic at 176 K for cryolava |
| Atmospheric retention | Jeans parameter per gas; warning below about 6 |
| Impact velocity | v² = v_∞² + v_esc², with v_∞ from orbital location and parent focusing |
| Crater cut-off diameter | From atmospheric column mass P/g (section 4.5) |
| Space weathering rate | Scaled by 1/a² for solar wind and micrometeorites; zero under a dense atmosphere |
| Scale height | H = kT / (μ g); used by the climate and scattering preview |
| Stellar luminosity history | Main-sequence evolution from stellar mass and age (a Sun-like star was about 70% as bright 4.5 Gyr ago); sampled by the loop's climate steps |
| Light of a host that is not a star (Phase 6R) | By what powers it: its own cooling, its spin, what falls into it, or nothing (section 4.18). Today every host is a star of 0.08 to 3 solar masses, its light tied to its mass |
| Figure (Phase 6R) | The equilibrium figure of spin, tide and interior, three semi-axes (section 4.14). Today the Darwin and Radau flattening to first order, a number nothing reads |
| Roundness (Phase 6R) | Whether the body rounded itself: the relaxation of its longest relief against its age, by its thermal history and material (section 4.14). In place of the 400 km guide |
| Melt fraction at the surface (5F) | The surface's temperature against the crust's solidus and liquidus (section 4.15) |
| Envelope (Phase 6G) | A hydrogen and helium layer in the mass-radius fit (Lopez and Fortney 2014), without which a sub-Neptune reads as an ice-rich body (section 4.16) |
| Deuterium burned (Phase 6G) | The share of its deuterium a body has burned by its age, from its mass and composition (Spiegel et al. 2011; section 4.16). The plausibility warning, in place of a fixed mass |

### 4.1 Primordial crust

Initial crustal thickness field: low-degree spherical harmonics (l ≤ 8) with an explicit l=1 term for a hemispheric dichotomy (Mars strong, Moon moderate, Earth weak) plus noise. Option: a giant impact as the dichotomy source (a Borealis-type basin, Andrews-Hanna et al. 2008). Elevation follows from Airy isostasy: a 35 km continental crust at Earth densities gives about +0.8 km, matching Earth's mean land height; a 30 km difference on Mars gives the 5 km dichotomy step. For mobile-lid worlds, continental nuclei (cratons) are seeded here.

The crust's mean thickness and type come from the first crust and the first shell (section 4.15), an icy body's from 5E and a rocky body's from Phase 6; the low-degree pattern stays this stated field or a giant impact until a cause is modelled.

### 4.2 Interior and heat budget

Tracked through the coarse loop: radiogenic production, tidal heating (constant unless eccentricity is scripted), mantle temperature with secular cooling, lithosphere thickness, cumulative radial contraction ΔR, magma production rate as the excess of heat flow over the conductive capacity of the lithosphere. Outputs feed tectonics (regime, contraction strain, plume count), volcanism (magma budget), and cratering (relaxation viscosity for ice).

### 4.3 Tectonics

The regime node selects which of these run. Regimes are not exclusive: a stagnant-lid world can have both contraction and plume loading.

**Mobile lid (Earth-type).** Kinematic plates on the coarse point set. Plate count derived from area and heat flow, overridable. Each plate has an Euler pole. Steps of 1 to 5 Myr over the simulated interval, with periodic re-organisation events when plates are consumed or grow too large.

- Divergent boundary: new oceanic crust with age 0; ridge at 2.6 km depth; seafloor deepens as d = 2600 + 365 √t m (t in Myr) to 70 Myr then approaches 5.65 km (Parsons and Sclater 1977), scaled by mantle temperature. This alone produces realistic bathymetry.
- Convergent, oceanic under continental: subduction. Trench at the margin (flexural profile to -8 to -11 km on Earth), volcanic arc 100 to 300 km inboard, crustal thickening and uplift (Andean type).
- Convergent, oceanic under oceanic: island arc and trench, older plate subducts.
- Convergent, continental against continental: collision. Crust thickens toward double, plateau forms behind the range (Himalaya-Tibet type), thickening propagates inboard with time.
- Transform: strike-slip offset of existing features.
- Continental rifting: a divergent boundary through continental crust produces a graben with flank uplift and volcanism; continued spreading produces a new ocean with thinned, tapering passive margins. These margins are the continental shelves.
- Hotspots: fixed points in the mantle frame. A volcano forms over the plume; earlier volcanoes are carried away and subside with crust age, producing seamount chains.
- Orogen age is tracked. Young belts are sharp and high; old belts are low and rounded after the erosion pass.

Study PlaTec and Cortial et al. 2019 before implementing; both solve the advection and re-rasterisation problem.

**Stagnant lid (Mars, Mercury, Moon type).**

- Global contraction: cumulative ΔR from cooling gives strain ε = 2ΔR/R (Mercury: 5 to 7 km, about 0.5%). Expressed as lobate thrust scarps with a power-law length distribution and total shortening equal to the strain, asymmetric profile (steep face, gentle back slope), height scaling with length (Enterprise Rupes: 1,000 km long, 3 km high). Scarps cut and deform existing craters.
- Plume loading: one or more volcanic rises (Tharsis: 5,000 km across, 7 km high) as broad domes. The thin-shell flexural stress field around the load gives radial extension on the flanks and concentric compression at the periphery. Faults form where stress exceeds yield: radial graben sets, concentric wrinkle ridges. One or a few graben can be selected (derived from the load size, overridable) to grow into a canyon system by wall collapse and erosion. Valles Marineris: 4,000 km long, 200 km wide, 7 km deep. Shield volcanoes then form on the rise, sized by the relief limit and magma budget, with nested calderas and landslide aureoles.
- Flood basalts: see volcanism.

**Episodic lid (Venus type).** A global resurfacing event at a chosen time resets the surface age everywhere except a retained fraction of high-standing deformed terrain (tessera, about 8% on Venus). Plains carry flow fields, coronae (annular ridges 100 to 1,000 km across with a central dome or depression), pancake domes, long lava channels. The crater population after the event is sparse, uniformly distributed and un-degraded. Albedo is nearly uniform basalt; the visual character lives in height and roughness.

**Ice shell (Europa, Ganymede, Enceladus type).**

- Tidal stress field from diurnal and non-synchronous rotation terms (Greenberg et al. 1998) gives crack orientation everywhere, including cycloids.
- Lineae along cracks: double ridges with a central trough, 1 to 2 km wide, hundreds of km long. Age sequence: new lineae cross old ones. Composition: hydrated salts, brown-red when young, fading as frost accumulates.
- Bands: dilational spreading zones 10 to 30 km wide where extension dominates.
- Chaos: melt-through regions where local heat flux is highest; rafted polygonal blocks in a hummocky matrix.
- Grooved terrain (Ganymede): extensional resurfacing bands of parallel grooves at 5 to 10 km spacing, bright fresh ice, cutting dark cratered terrain. Resurfaced fraction is a parameter (Ganymede about two thirds).
- Breaks that stay open (Enceladus): a shell that thickens squeezes its ocean until it breaks where it is weakest, and a tide strong enough keeps the break from freezing (F500 to F502). Near either pole or nowhere: a terrain with a few parallel fissures (130 km long, 35 km apart), plume fallout brightening the surrounding region, young terrain there and ancient cratered terrain elsewhere.
- Viscous relaxation of craters: relaxation time τ = 4π η / (ρ g λ) for wavelength λ, with η strongly temperature dependent. Large craters relax first, producing palimpsests and shallow, flat-floored forms.

### 4.4 Volcanism

Rate from the magma budget. Distribution from the tectonic stage: arcs, rifts, hotspots, plume rises, or (stagnant lid without plumes) scattered vents and fissures.

- Shield volcanoes: low slopes (4 to 6°), diameter set by magma supply and relief limit. On low-g bodies they are enormous (Olympus Mons: 600 km across, 22 km high). Calderas as nested collapse pits.
- Stratovolcanoes at arcs: steeper cones, 20 to 40 km across, 2 to 4 km high.
- Flood basalts and plains: eruption volume filled by topographic flooding from the vent (priority-flood fill), so lava follows terrain. Basin floors flood first. Older craters partly flooded keep their rims where the rim stands above the fill (ghost craters). Each flooding episode resets the surface age and composition of the filled cells. Lunar maria occur where crust is thin and basins exist, so the nearside-farside asymmetry emerges from the dichotomy.
- Wrinkle ridges on plains: compressional, concentric to basin loads.
- Lava channels and rilles.
- Io regime (heat flow above about 1 W/m² on a rocky body): resurfacing outruns impacts, so no craters survive. Hundreds of paterae (10 to 200 km, Loki 200 km) concentrated at low latitudes. Fresh silicate flows are black, then whiten under SO2 frost over the resurfacing timescale. Plume deposits form rings: red short-chain sulfur near the vent, white SO2 frost further out. Mountains are tectonic blocks (steep isolated massifs up to 17 km) from crustal subsidence under burial, not volcanic edifices. Between the Io extreme and a dead world the model is continuous: the ratio of resurfacing rate to crater production sets how many craters survive.
- Cryovolcanism (icy bodies with heat): ammonia-water or brine flows and domes, smooth resurfaced plains, plume fallout brightening, bright salt deposits in crater floors (Ceres-type). Relaxation and tectonics interact with it.

### 4.5 Impact cratering

**What strikes a world** ([ADR 0012](docs/adr/0012-what-strikes-a-world.md), F478 to F482). Rubble left from the planets' birth, asteroids and comets, each with its own sizes and its own history. All meet the world by one law of delivery, from the masses and orbits of its system. No law reads the host's light for how often, how long or how fast, so they hold round any host. The Moon alone sets how much there was. The top-level "crater density" multiplier scales the whole. The giant planet beside the belt, the heaviest neighbour, how much rubble is left and a late bombardment are inputs.

**Impactor to crater.** Pi-group scaling in the gravity regime (Holsapple 1993) in the form used by Collins, Melosh and Marcus 2005: transient diameter D_t = 1.161 (ρ_i/ρ_t)^(1/3) L^0.78 v^0.44 g^(-0.22) sin^(1/3)θ. Final rim diameter: 1.25 D_t for simple craters; 1.17 D_t^1.13 / D_sc^0.13 for complex (Croft collapse). Impact velocity from section 4.0.

**Morphology scaling.** Simple-to-complex transition diameter D_sc scales as 1/g for silicate targets (Moon 15 to 18 km, Mercury about 10 km, Mars 6 to 7 km, Earth 3 to 4 km). Icy targets transition at several times smaller diameter for the same g (Ganymede 2 to 3 km). Peak-ring onset about 140 km on the Moon, multi-ring onset about 300 to 400 km, both scaling similarly. Ring spacing ratio about √2.

Dimensions (D in km, depths from the rim's crest to the floor; F483):

- Simple: depth 0.196 D^1.01, rim height 0.036 D^1.01, bowl profile, depth-diameter about 0.2 (Pike 1977).
- Complex: depth 0.13 D_sc^0.55 D^0.45, one law for rock and ice, and no more than a basin's of its width (Williams and Zuber 1998). The rim is 0.35 of that. Flat floor, terraced walls, central peak height 0.032 D^0.9.
- Peak ring and multi-ring basins: inner ring, rim massifs, radial sculpture, antipodal disrupted terrain for the largest.
- Ejecta: a complex crater lays beyond its rim what it dug inside. Two radii out that is close to the measured 0.14 R^0.74 (r/R)^-3 (McGetchin et al. 1973). Continuous to about one radius beyond the rim, rays to 10 to 15 radii for fresh craters. Rampart (fluidised) ejecta where the target holds volatiles. Secondary chains and clusters outside the continuous ejecta. Oblique impacts give elongated forms and butterfly ejecta at low angles (rare, sampled from the impact angle distribution).

**Time integration.** Craters above the loop threshold are emplaced inside the forward loop at the step they form and are then acted on by everything that follows: diffusion, fluvial breaching, lava flooding (ghost craters), dust infill, scarp cross-cutting, plate transport and deformation, subduction, later impacts. Their position, diameter, type and age are also recorded as features so the finishing pass can add their resolved morphology (terraces, peak ring, rim crest detail, ejecta texture) on top of the evolved low-frequency form carried by the coarse grid. Sub-threshold craters are emplaced in the finishing pass in age order, with ages sampled from the flux history and capped by the surface age of the cell they land on. This is what produces saturated ancient terrain beside sparsely cratered young plains. On a mobile-lid world the age cap alone removes nearly every crater from oceanic crust, and the erosion integral removes most of the rest from wet continents, which is why an Earth-like comes out almost crater-free, as it should.

**Degradation.** For simulated craters, degradation is whatever the subsequent loop steps did to them. For replayed craters it is computed from the cell's process history between the crater's age and the output epoch, using the rate fields the loop produced:

- Linear diffusion uses a pre-blurred crater profile with σ² = 2∫κ dt over the crater's lifetime. Lunar κ is about 5.5 m² per Myr (Fassett and Thomson 2014). Other bodies scale by crater production, gravity and impact speed. The hillslope pass adds the nonlinear part of impact stirring on steep ground (F448).
- Infill: floor raised by the deposition integral since the crater's age (dust, later ejecta, lava). Lava that arrives after the crater partly buries it and leaves a ghost rim where the rim stands above the fill. Lava before it leaves the crater fresh on top.
- Fluvial breaching and floor sedimentation proportional to the integrated fluvial intensity since the crater's age, followed by the full-resolution refinement iterations, which carve real channels through rims where drainage demands. Done for the walls' own valleys, the floor's fill and the sediment about the crater (F471, F472). A river that breaks through a rim from outside is not.
- Deformation: the crater is stamped in the coordinates of its formation time and pushed through the displacement accumulated since then. Rigid plate motion moves it whole. A rift that opened after it tears it in two. A transform offsets it. A contraction scarp younger than it cuts it. Shortening in an orogen flattens it. The loop stores per-step plate assignments and a coarse non-rigid displacement field so this composition is cheap.
- Overprinting by younger craters comes from the age ordering.
- Sublimation degradation on ice (knobby terrain, Callisto type) and viscous relaxation (section 4.3), from the integrated temperature history.
- Space weathering darkens and reddens exposed surfaces with maturity m = 1 - exp(-t/τ_sw), τ_sw of order 1 Gyr at 1 AU. Ray contrast fades as (1 - m).

The result is a continuous degradation sequence by age: fresh rayed craters on top, subdued rimless rings beneath, and basins visible only as circular lows and arcuate massifs. That sequence is what crater-counting geologists read, and it is the main visual signature of an old surface.

**Atmospheric filtering.** Minimum crater diameter grows with atmospheric column mass P/g. Anchors: Venus 1.5 to 3 km, Earth 100 to 200 m for stony impactors, Mars a few metres, Titan several km. A power-law fit on P/g with exponent near 0.6 is the starting point.

**Giant basins.** Sampled from the production function or placed explicitly by the user (count, diameter, location, age). Multi-ring structure, rim massifs, ejecta sculpture, antipodal terrain, subsequent lava fill and later cratering all follow automatically.

### 4.6 Climate

Runs on a coarse cubesphere (F=64 to 128) whenever surface pressure is non-negligible. Also runs in a degenerate mode for airless bodies to give surface temperature for volatile stability.

**Insolation.** Computed for arbitrary rotation state: period, obliquity, eccentricity, and locked. Annual and diurnal averaging by rotation regime. Obliquity above 54° puts the annual insolation maximum at the poles, which moves ice to the equator. Locked bodies get a substellar-centred field.

**Energy balance.** Two-dimensional diffusive energy balance (North 1975 form): heat capacity by surface type, insolation times co-albedo, outgoing longwave A + BT generalised through the greenhouse optical depth, horizontal transport D∇²T with D scaled by pressure and rotation rate following Williams and Kasting 1997. Ice-albedo feedback included. Ocean heat transport added where seas exist.

**Downscaling.** Climate fields are produced on a coarse cubesphere but are never applied to the surface at that resolution. Temperature is downscaled to the surface grid with the lapse rate on the fine elevation plus aspect and slope terms. Precipitation is downscaled with orographic lift from the fine slope and the wind. All thresholds are evaluated on the downscaled fields (section 4.12).

**Circulation.** Hadley cell edge latitude from Held and Hou 1980, scaling as (g H Δ / (Ω² a²))^(1/2). Fast rotators get multiple cells and jets; slow rotators and locked worlds get a single cell from substellar to antistellar or from equator to pole. Surface wind field: zonal bands with the right sign per cell, meridional components, deflection by rotation, and a thermal-gradient component for locked worlds. This wind field drives moisture transport, dust and clouds.

**Moisture and precipitation.** Saturation vapour pressure by Clausius-Clapeyron for the working volatile (water, methane, ammonia). Evaporation from liquid surfaces, advection along the wind field, condensation where converging or lifted orographically (vertical velocity from wind dotted with slope), depletion downwind. This gives rain shadows, subtropical deserts under descending branches, equatorial maxima, and wet windward coasts.

**Clouds.** Produced by the weather and cloud stage (section 4.7), which runs a dynamical model at the output epoch. The climatological circulation above serves the time loop; the weather stage produces the snapshot winds and the cloud layers.

**Biomes (Phase 8).** Köppen-type classification from temperature and precipitation. Each class carries coverage and pigment reflectance. Pigment is a parameter defaulting to chlorophyll.

### 4.7 Weather and clouds

Clouds are the largest single visual element on many worlds and the first thing that gives a planet away as procedural. The approach has three levels: a dynamical weather model that produces the synoptic structure, a classification that turns its fields into amounts of each cloud type, and detail recipes that give each type its texture at export resolution, conditioned on the fine terrain. Nothing is drawn where the dynamics do not call for it.

The stage runs in the finishing pass at the output epoch. The climatological circulation of section 4.6 serves the time loop; this stage produces the snapshot.

**Weather model.** A two-layer moist shallow-water model on the coarse cubesphere (F=128 to 256, about 1° to 0.5°). Rotation from the body's actual rotation state, including the orbital rate for locked bodies. Bottom topography from the smoothed elevation, so ranges block, deflect and launch stationary waves. Thermal forcing by relaxation toward a radiative-equilibrium thickness set by the surface temperature field: zonal for rotators, substellar-centred for locked bodies, offset by the season parameter, with an optional diurnal cycle keyed to a subsolar longitude parameter. Bottom friction. One moisture tracer per working condensable: evaporation over liquid (weakly over ice), advection, saturation by Clausius-Clapeyron, condensation into cloud water with latent heating, removal as precipitation on a timescale. Spin up for about 60 model days until eddy statistics are steady, then take a snapshot or a sequence.

What emerges without being drawn: baroclinic eddies along the storm tracks for rapid rotators (the reason for two layers rather than one), jets and their meanders, a single thermally direct cell for slow rotators, equatorial superrotation and the eastward shift of the substellar cloud for locked bodies (Showman and Polvani 2011, Penn and Vallis 2017), the regime change from banded rapid rotators through Rhines rotators to slow rotators (Haqq-Misra et al. 2018), and stationary waves downstream of large ranges, including a Venus-type bow over a highland. Resolution limits are stated plainly: 1° resolves cyclones of a few thousand km but not hurricanes, the fine structure of fronts or any mesoscale texture. Those come from the next two levels. For a body with no atmosphere to speak of, the stage runs in a degenerate mode: plumes only.

**Cloud type classification.** Per coarse cell, the amount, height and composition of each type, from the dynamics and thermodynamics:

| Type | Where the fields put it | Height |
|---|---|---|
| Deep convection: clusters, anvils | Low-level convergence with conditional instability and moisture: the convergence zone at the thermal equator or substellar point, the warm sector of cyclones, warm land in the afternoon when the diurnal option is on | High tops |
| Frontal stratiform | Ascent along strong horizontal temperature gradients in the eddies; this draws the comma and its trailing band | Mid to high |
| Stratocumulus and stratus | Subsidence over a cool surface with a moist lower layer: cold eastern ocean margins at subtropical latitudes, sea-ice margins, cold-air outbreaks behind fronts | Low |
| Shallow cumulus | Weak subsidence over warm liquid with moderate humidity: the trade belts | Low |
| Cirrus | Upper-layer moisture, anvil outflow advected by the upper wind, jet streaks | High |
| Polar hood and stratospheric condensate | Upper-layer temperature below the condensation point of any atmospheric species over the winter pole, bounded by the polar vortex: water ice on a Mars-type, ethane, HCN and benzene ice on a Titan-type, CO2 ice where cold enough | High |
| Fog and valley stratus | Near-saturated surface air with light wind under an inversion: basins, canyons, cold land at dawn, air crossing cold water or an ice edge | Surface |
| Dust | Lifting rate from the aeolian stage times wind and availability. Regional storms where lifting is strong and coherent: frontal passages, the retreating cap edge in spring, deep basins. A global storm option raises background optical depth to a chosen value | Low to mid |
| Plumes | Active vents from the volcanism stage emit a column to a height set by vent energy, gravity and pressure, bent downwind into a trail whose length is wind speed times settling time. Composition sets colour: SO2 frost white, Triton-type particulates dark, water ice white | By vent |
| Tropical cyclones | Placed as parametric primitives where the dynamics allow: warm liquid surface above a species-specific threshold, 8 to 30° from the equator, low shear, seeded by the vorticity field. Count derived, overridable | Low to high |
| Planetary-scale wave | For superrotating thick atmospheres, an equatorial wave with tilted mid-latitude arms superimposed on the dynamically produced banding (the Venus Y). Contrast derived near zero in visible light, higher for a UV-like look | Deck |

Tropical cyclones and the Venus wave are the two places where a structure is placed rather than emergent. Both are labelled as such in the UI.

**What is not a map.** Maps carry what varies across the surface; parameters carry what is a property of the atmosphere. Photochemical haze (tholin on methane-rich worlds, sulfuric acid aerosol on SO2-rich ones) and the background dust loading of a Mars-type atmosphere are smooth aerosol layers, best rendered by the renderer's own Mie term with a density profile. ExoGen does not generate maps for them. The sidecar carries the derived parameters: Rayleigh coefficients from composition and pressure, scale height, and for each aerosol its asymmetry parameter, its colour and a table of its extinction by height over the climate's places at the output's season (the user, 2026-11-19): by latitude on a fast spinner, by latitude and longitude where the climate keeps its longitudes, as on a body locked to its star, whose haze forms by day and is carried by its day and night's flow; so that Titan's hemispheres, its winter hood and its detached layer can stand in it, which a scale height times a latitude curve could not hold. A map of the haze's column optical depth, drawn from the same table, is a convenience for renderers without a volume. The haze is the climate's today, one layer over the whole body, its amount a stated index (`atmosphere.haze_production`, provisional) and its depth by height Huygens's; its hemispheres and seasons wait for its transport in the weather model (5G). The globe preview's scattering toggle uses the same parameters. The dust class below holds only the spatially structured part: storms and fronts.

**Terrain coupling.** The terrain shapes clouds at two scales. In the dynamics it is the lower boundary: large ranges deflect flow, anchor stationary waves and set where storm tracks run. In the recipes the fine terrain controls the edges:

- Windward slopes carry cloud in proportion to the upslope wind component, with a sharp clear edge at the crest on the lee side. This is the hard edge along a range.
- Lee waves as parallel bands downstream of a crest, wavelength scaling with wind speed over stability, resolvable at 16k on an Earth-sized body.
- Cap clouds over isolated peaks; afternoon convection over high ground.
- Fog fills valleys and basins as a level set below the inversion height on the fine terrain, so its edge follows the terrain exactly. Canyon fog on a Mars-type world comes from this rule.
- Vortex streets downstream of islands and isolated mountains that penetrate a stratocumulus deck: alternating vortices at a spacing of four to five obstacle widths, decaying downstream.
- Convergence lines along coastlines from land-sea breezes, which trace the coast.
- Cloud streets starting at a coast or ice edge in cold-air outbreaks, aligned with the wind, so the edge of the street field is the coastline.
- Plume trails from vents, and dust sources tied to the dust and sand fields of the aeolian stage.

**Detail recipes.** Each type has a texture recipe at export resolution: cellular convection with closed and open cells for stratocumulus, streets and popcorn for shallow cumulus, clusters with anvils spreading along the upper wind for deep convection, banding and a dry slot inside the comma for frontal cloud, curl-noise streaks with fall-streak texture for cirrus, spiral streaks for hoods, lobate fronts with convective texture for dust storms, a narrow umbrella and dispersing trail for plumes, an eye, eyewall and log-spiral bands under a cirrus canopy for tropical cyclones. All textures are advected and oriented by the local wind and conditioned on the coarse amounts, so there is no cloud where the dynamics put none.

**Export: one map set per cloud class.** Cloud types are never merged into a single map by default, because they need different treatment downstream: a dust storm is not lit, animated or scattered like cirrus. Types are grouped into classes by material, phase and altitude band, and each class is exported on its own:

| Class | Contents | Material and phase | Maps |
|---|---|---|---|
| low | Fog, stratus, stratocumulus, shallow cumulus | Droplets or small crystals of the working condensable | Optical depth, base height, top height |
| mid | Frontal stratiform, altostratus, altocumulus | Mixed phase | Optical depth, base height, top height |
| convective | Deep convective towers, eyewalls | Mixed phase, tall | Optical depth, base height, top height |
| high | Cirrus, anvils, polar hoods, stratospheric condensate | Ice crystals | Optical depth, height |
| dust | Regional and global dust storms, dust fronts | Mineral particulates, colour from the surface composition at the source | Optical depth, top height, colour |
| plume | Volcanic and cryovolcanic plumes and trails | Particulates or condensate by vent composition | Optical depth, height, colour |

Optical depth is exported linear in float16 EXR, with an 8-bit alpha convenience copy (1 − e^−τ). Heights are in km above the datum. A cloud type ID map records the dominant type per pixel. The sidecar lists discrete features (tropical cyclones with centre and radius, storms, plumes with their vent) and, per class, the species, phase, particle size regime, colour in linear RGB and typical altitude range, so a renderer can set its own phase function and placement. A single composite RGBA map with a height map remains available as a convenience, built by compositing the classes top down with their colours. A cloud shadow bake for a given sun direction is an option. Because the weather model is time-stepped, a sequence is cheap: N snapshots at a chosen interval, per class, for animated layers.

**Cloud regimes by world type.** What the stage should produce for the cases that matter:

| World | Expected result |
|---|---|
| Earth-like | Global cloud fraction near two thirds; a broken convective band near the thermal equator; trade cumulus fields; stratocumulus decks off cold subtropical west coasts; trains of comma-shaped cyclones with frontal bands along both storm tracks; cirrus along the jets; clear subtropical highs over the deserts; tropical cyclones over warm oceans in season; afternoon convection over warm continents |
| Mars-like | Sparse water-ice cirrus; a winter polar hood bounded by the vortex; an equatorial ice-cloud belt near aphelion; afternoon orographic clouds over the big shields with lee streaks; morning fog in canyons and deep basins; dust storms at the cap edge in spring and in the deep basins, with a global storm option |
| Venus-like | A complete deck; dynamically produced banding under superrotation; a faint planetary-scale Y pattern; a polar vortex; a stationary bow over the main highland. Nearly featureless in visible light, which is correct |
| Titan-like | Haze is a renderer parameter, not a map. Under it: a cluster of convective methane clouds over the summer pole, thin mid-latitude methane streaks, a broad stratiform ethane cloud over the winter pole, and a faint stratospheric condensate hood (HCN and benzene ice) that the generic condensation rule produces but that has little visual effect. In visible light the haze hides most of this, which is correct; the maps exist for renderers that look through it |
| Triton-, Io-, Enceladus-like | No weather. Plume columns from active vents bent into thin downwind trails, deposition streaks on the surface from the same vents, thin condensate wisps near the plume heights |
| Locked ocean world | A convective cloud shield over the substellar point for slow rotators, shifting east and breaking into a banded pattern as the rotation period shortens; a cloud and precipitation belt at the terminator where day and night flows converge; a clear night side |
| Locked desert world | Little cloud. Thin ice cloud near the terminator, nightside frost fog over cold traps, dust lifted by the substellar convection and carried toward the terminator, dust storms along the terminator front |
| Hot dry desert world | Sparse fair-weather cumulus; haboob-type dust storms with lobate fronts in the dust class; a persistent background dust loading as a sidecar aerosol parameter rather than a map; cirrus; what little cloud exists at high latitudes and over any remaining water |
| Cold dry frozen world | A dry atmosphere over a bright surface: thin cirrus, polar stratus along a weak storm track, blowing-snow streaks downwind of ridges; low cloud amount overall, and little visual effect against the ice |

**Limits.** The dynamical model is the second largest piece of numerical work after plate tectonics. The structural realism it buys is the point: cyclones, jets, superrotation and substellar shields emerge from it, and hypothetical worlds extrapolate sensibly because the physics does. What it does not buy is photograph-level realism of individual systems. Mesoscale texture at 16k depends on the recipes, tropical cyclones and the Venus wave are placed, and a map is a snapshot of weather on one day. A fallback exists if the model proves troublesome for a body class: the climatological circulation of section 4.6 with the structured primitives, which gives a weaker but acceptable result.

### 4.8 Volatiles and hydrosphere

- Phase state per species at local temperature and pressure.
- Sea level from inventory: find the level z such that the integrated volume below z equals the liquid inventory (bisection on the hypsometric curve). Connected-ocean assumption by default; priority-flood lakes with a volume budget as an option. This is how land-to-sea ratio follows from inventory and topography rather than from a slider.
- Cold traps: ice accumulates where annual mean temperature is below the frost point at the species' partial pressure. Polar for low obliquity, equatorial for high obliquity, hemispherical for locked bodies. With limited inventory and a locked body, the nightside takes it all.
- Sea ice where the liquid's surface temperature is below its freezing point. The edge sits on that isoline with a marginal zone of broken floes. Shelves form where land ice flows onto frozen or near-freezing water.
- Seasonal caps as an option, exported as a second state.
- Volatile transport between traps and warm regions over time (Pluto type), producing bright ice in cold traps and exposed dark substrate elsewhere.
- Subsurface oceans do not render but set ice-shell thickness, which sets the ice tectonics style.

### 4.9 Surface processes

Each process is on or off and scaled by the derivation. In the coarse loop hillslopes shed material before rivers route it. In the finish, mass wasting precedes glacial erosion and then fluvial erosion, so drainage sees troughs and moraines (F447, F448). Aeolian transport, sublimation and weathering follow.

- **Mass wasting.** Slope-dependent diffusion everywhere, rate by temperature and regolith. Landslides where slopes exceed the angle of repose (canyon walls, crater walls, volcano aureoles).
- **Fluvial** (requires a surface liquid). The primary path follows local descent across cube faces and corrects accumulated sideways error (F449). On broad slopes runoff can spread within its basin (F450). Basins fill, spill and merge across their lowest passes (Barnes et al. 2021). Solve incision implicitly from the mouths upstream, summing K₂ (Aᵢ^0.5 Sᵢ)² over downhill paths (F445). Effective draining area Aᵢ follows discharge. K₂ depends on liquid density, gravity and rock strength. Sediment follows the water into basins and the sea. Dendritic valley networks on old wet terrain. Catastrophic outflow channels as an optional event type.
- **Glacial.** Ice thickness where mass balance is positive; shallow-ice flow with temperature-dependent softness; erosion proportional to sliding speed; U-shaped broadening and overdeepening of valleys, fjords at coasts, moraines at margins; ice sheets flatten and bury terrain. Margins over land are set by flow against ablation, so they are lobate, follow valleys and carry a debris-darkened zone. Where ice reaches open water it ends in a calving front: a cliff tens to a hundred metres high with icebergs as marginal texture. Where it reaches water below freezing it floats as a shelf, with the grounding line visible in the slope field and a straight seaward edge merging into sea ice. Nitrogen glaciers on Pluto-type bodies use the same code with different constants.
- **Aeolian.** Surface wind stress from the climate wind field and atmospheric density. Threshold friction speed from the Iversen-White relation: low gravity and dense air make sand mobile at low wind (Titan), thin air needs strong wind (Mars). Dust accumulates where stress is below threshold (basin floors, lee sides), is stripped where above (plateaus, wind corridors). Wind streaks downwind of craters with length proportional to diameter. Dune fields where sand supply exists in basins and crater floors: dark basaltic sand on Mars, dark tholin sand on Titan; dune orientation from the wind field feeds roughness and normals. This stage produces most of Mars's albedo pattern and Titan's equatorial dark belt.
- **Sublimation and periglacial.** Pitting of volatile ice (Swiss-cheese and scalloped terrain), penitente and bladed terrain as a texture class at high elevation on cold methane-ice bodies, convective cell texture on thick nitrogen ice plains, sublimation lag darkening.
- **Space weathering** (airless). Maturity accrues on exposed cells, resets on fresh ejecta and new lava. Maturity controls albedo and spectral slope.
- **Chemical weathering** (atmosphere-surface interaction). Oxidation of iron-bearing surfaces at a rate set by oxidant availability (O2 and water vapour), temperature and exposure time, producing nanophase oxide and hematite fractions (red to orange, Mars). Tholin deposition from CH4 and N2 photochemistry at a rate set by UV flux and methane mixing ratio, dark red-brown where not buried by fresh frost (Pluto's low latitudes, Titan's plains and dunes). Sulfur and SO2 frost on Io-type bodies. Salts and evaporites where liquid has retreated (bright) and along ice-shell cracks (brown). Carbonaceous dark lag on cold outer bodies. Hemispheric asymmetry for locked moons of giant planets: leading-side darkening from dust, trailing-side reddening from plasma. Thermal segregation runaway between dark and bright terrain (Iapetus type) as an option.

### 4.10 Materials and colour

Each cell holds fractions of end-members. Each end-member has a reflectance spectrum from a measured source (USGS Spectral Library v7, RELAB, published PDS spectra). Albedo RGB = spectrum mixed linearly (Hapke intimate mixing as a later refinement), integrated against the CIE 1931 colour matching functions under an equal-energy illuminant, converted to linear sRGB (ACEScg as an export option). Illuminant and star colour are deliberately left to the renderer.

**Controls.** Composition class sets defaults only. The user controls the bedrock type, the baseline regolith mixture, the volatile inventory (which ices exist) and may add custom end-members with a spectrum or an RGB; the processes decide where each material ends up. A world with nitrogen ice over water-ice bedrock comes from an inventory holding both species and a temperature that freezes both, not from a palette choice, and any of these derived nodes can be pinned to compose a surface by hand.

Initial end-member set (about 25): mature and fresh anorthositic regolith, mature and fresh mare basalt, fresh basaltic lava, oxidised fine dust, dark basaltic sand, olivine sand, hematite, water ice frost (fine) and coarse ice, CO2 frost, N2 ice, CH4 ice, tholin (Titan type and Pluto type), S8 sulfur, SO2 frost, short-chain red sulfur, white salts and carbonates, evaporite chlorides and sulfates, hydrated brown salts, carbonaceous dark material, quartz sand, soil, snow, sea ice, vegetation pigment. Each appears where a process makes it: quartz sand from a granitic crust worn by water, evaporites where a closed basin's water evaporates, olivine where weathering is weak and transport sorts the dense grains together. Users can add end-members with a spectrum or an RGB.

Liquid bodies: colour from the absorption spectrum of the liquid and depth, R(λ) = R_bottom e^(-2 a(λ) z) + R_deep(λ)(1 - e^(-2 a(λ) z)). Water goes turquoise over shelves and deep blue over basins. Liquid methane is near black.

Roughness: per-material baseline (fresh lava rough, dust mantle smooth, ice plains smooth, fresh ejecta rough, water near zero) combined with micro-slope statistics from the detail model. Specular F0 by material. Metallic is zero everywhere by default. A wetness option raises specular and darkens albedo near liquid.

### 4.11 Detail synthesis

Simulation resolution is 2k to 8k equivalent. Export resolution is up to 16k single file, 32k tiled. The gap is filled per tile by detail that is conditioned on the simulated state, never by uniform noise:

- Continue the crater production function below the simulated size limit, deterministic per tile from the seed, respecting each cell's surface age and the atmospheric cut-off.
- Extend drainage: tributary synthesis along existing valleys following the flow direction field.
- Ridge detail in mountains aligned with the macro slope and orogen direction.
- Dune textures in dune fields, oriented by the wind field.
- Flow lobes and channels on young lava units; polygonal and hummocky textures on chaos and grooved units; pitted texture on sublimating ice.
- Fault-scarp fine structure along mapped faults.

Each recipe produces height, composition and roughness detail together. Each boundary type in section 4.12 has an edge treatment: crenulation and icebergs on calving fronts, fine lobes and moraines on flow margins, floe texture on sea-ice margins, tapered streak ends on dust boundaries, aspect-dependent patchiness along snow lines, embayments and islands of old terrain along lava contacts.

Each unit ID has a detail recipe. The recipe set is the place where a trained eye adds realism without touching the physics.

### 4.12 Boundaries and variation

The realism of a planetary map lives in its edges. A noise field has one kind of edge everywhere. A real surface has many, and each is the signature of the process that made it. ExoGen does not choose edge styles. They follow from the pair of processes that meet at the boundary, from the age of the feature, and from what has acted on it since. This section makes that explicit so it can be tested.

| Mechanism | Geometry | Height edge | Albedo edge | Examples |
|---|---|---|---|---|
| Level set of a flat liquid surface | Exactly determined by topography; the fine structure is the topography's | Sharp | Sharp from land to water, then graded within the water by depth | Shorelines, lakes, Titan seas, nitrogen ice filling a basin to a level |
| Threshold of a smooth field | Isoline of the downscaled temperature or frost point; follows ridges and valleys through the lapse rate | None or small | Sharp line, soft coverage near it | Snow line, sea-ice edge, frost line, seasonal cap edge |
| Flow front over land | Lobate; ponds in lows, tongues down valleys, stops where it freezes or where ablation wins | Sharp step at the front | Sharp fresh-on-old contact | Lava margins, maria embayments with islands of old terrain, glacier and ice-sheet margins, landslide aureoles, cryolava |
| Flow meeting water | Calving cliff, or a floating shelf with a straight seaward edge | Very sharp | Very sharp | Ice sheet reaching open ocean, ice shelves |
| Fault-bounded | Linear or arcuate traces, one side up | Sharp step | Weak unless fresh material is exposed | Scarps, graben walls, grooved bands, lineae, rift flanks |
| Impact | Circular rim; radial and lobate ejecta; rampart edge | Sharp rim when fresh | Sharp ejecta edge when fresh; rays feathered and radial | Craters, basins, ramparts |
| Transport deposit | Follows wind stress or fallout distance; thins gradually | None to gentle | Graded over tens to hundreds of km; tapered streaks | Dust, sand sheets, plume fallout, tholin mantles |
| Age or exposure controlled | Continuous except across resurfacing contacts, where it steps | None | Graded with age; stepped at contacts | Space weathering, oxidation, ray fading |
| Resurfacing contact | The outline of the younger unit | Inherited from the unit | Sharp step in every age-dependent property | Plains against highlands, grooved against dark terrain |

Two consequences matter most. A sharp threshold applied to a smooth field gives a sharp edge, so phase changes and water levels turn gentle climate gradients into crisp lines. A diffusive transport process gives a graded edge, so dust and fallout never have crisp lines. Those two rules cover most of what makes a map read as real rather than as noise.

**Age softens edges across all feature types.** The age-ordered replay (section 3.4) applies to scarps, flow fronts, lineae and rims alike. Fresh features are sharp. Old ones are rounded, mantled and cut by whatever came later. Sharpness is a function of mechanism, age and later processes, never a style setting.

**Climate fields are never applied at coarse resolution.** Temperature is downscaled to the surface grid with the lapse rate on the fine elevation plus aspect and slope terms. Precipitation is downscaled with fine-scale orographic lift. Every threshold (freezing, frost point, snow line, sea-ice edge) is evaluated on the downscaled field, so its isoline follows real ridges and valleys rather than the smooth coarse field. Flow and transport processes then reshape the thresholded result on the fine grid.

**Worked example: a tidally locked ocean world.** The substellar region is open ocean. Toward the terminator the sea surface crosses its freezing point and sea ice begins: a sharp edge on the ocean-surface freezing isoline, with a marginal zone of broken floes as texture. On nightside land, snow accumulates in the cold trap and the ice sheet flows under its own weight toward the terminator and down into valleys. Over land its margin is lobate, with tongues in valleys and a debris-darkened zone where ablation exposes entrained regolith. Where the ice sheet reaches a coast with open water it ends in a calving cliff: a sharp step in height and albedo, with icebergs as marginal texture. Where it reaches a frozen sea it floats as a shelf that merges into the sea ice. One cap, four different edges, chosen by the land-sea layout under the terminator rather than by a parameter. Convective cloud sits over the substellar point, and the terminator belt is where liquid, ice, land and cloud all meet.

**Variation within units.** Colour and relief inside a unit come from four sources: the process fields themselves (dust thickness varies continuously with wind stress, maturity with exposure, frost with each slope's temperature), the resolved-scale surface processes of Phase 5 (small-crater gardening, sublimation pitting, regolith creep, dune patches, flow lobes), noise modulated by physical fields at every scale up to the regional (principle 16: the shades across the lunar highlands, Io's grey-green regions), and the sub-grid statistics of the Phase 7 detail pass for grain size and roughness below the simulation grid. Every detail recipe produces height, composition and roughness detail together, so colour variation is tied to relief variation rather than painted over it. Noise may warp and vary the outlines and tones the processes leave, conditioned on their units and fields, at any stage and at any scale; it never sets a unit's colour or a feature's place on its own, and no process is deferred to the detail pass: the organisation of a real surface is physics first, and noise modulated by its fields carries it to a realistic look where the physics' functions stop.

### 4.13 Outputs

See the table in section 0. Height is exported in metres relative to a chosen datum. Oblate bodies can export relative to the reference ellipsoid. Normals are computed from the spherical gradient so polar pixels are correct. Sidecar JSON carries parameters, derived values, seeds, legend for unit IDs, datum, radius, and units for every map.

Atmosphere: no maps. The sidecar carries the derived scattering parameters (Rayleigh coefficients from composition and pressure, scale height from section 4.0, and per aerosol its asymmetry, colour and extinction by height over the climate's places, section 4.7) so a renderer can build its own atmosphere and haze. The globe preview's scattering toggle uses precomputed single and multiple scattering (Bruneton and Neyret 2008) from the same parameters. It is a preview, not an export, and it is deferrable.

Atmosphere profile (the user, 2026-11-10). A single exponential with one scale height describes an isothermal air of one gas. The sidecar therefore also carries the radiative-convective column's profile as a table by height, from its hydrostatic integration: altitude, pressure, temperature, density and mean molar mass; the Rayleigh scattering coefficient at reference wavelengths, from the composition's refractive indices and the gas's density (Bodhaine et al. 1999); the gases' absorption in the visible where it colours an air (ozone's Chappuis band, which colours Earth's twilight; methane's red bands, which make an ice giant blue); and for each haze or aerosol the model holds, its extinction, single-scattering albedo and asymmetry by height. The body's mean profile first, then a warm and a cold one where they differ (equator and pole, day and night). The single exponential fails chiefly on what is not Rayleigh's: Venus's scale height falling to a third toward its cloud tops, Mars's dust, Titan's haze with its own distribution. The table's main gain is the temperature's structure and the hazes' place in it. The first version is smooth and climatological: detached hazes and dust layers need microphysics and the weather, and an air warmed aloft by an absorber the model does not hold (Venus's deck, Mars's dust) stands too cold there. Checked against the US Standard Atmosphere (1976), VIRA (Seiff et al. 1985), Huygens's descent (Fulchignoni et al. 2005) and Titan-GRAM, the Mars Climate Database and Mars-GRAM, and the Galileo probe (Seiff et al. 1998). Built by F404 (M92): the mean, warm and cold tables with altitude, pressure, temperature, density, molar mass, the vapour's share, the Rayleigh coefficients at 440, 550 and 680 nm and a methane haze's extinction, checked against the US Standard Atmosphere, Pioneer Venus's probes, Huygens and Pathfinder (5C's Open list holds what they found); against ERA-Interim's annual means since M93. Each table's condensate decks by F409 (M96), a diagnostic until the weather's cover. Not yet: the gases' visible absorption, the hazes' single-scattering albedo and asymmetry, and the haze's table by place (5G).

The emissive map, the rings' strip and the figure's axes: sections 4.15, 4.17 and 4.14.

Context, not resources (the user, 2026-11-20). ExoGen exports no resource maps (section 0's non-goals). It exports what its processes derived, each under the name of what it is, for a designer's own rules to place resources by: the units, their rock in the legend (anorthosite, basalt and its titanium, continental crust, ice, salt); the surface's and the crust's ages; the heat flow by place and the heat-producing elements' concentration (section 4.15); the ground's ice in cold traps, caps and under its lag, from the cryosphere maps; the water's history, the rivers' discharge, the lakes and the closed basins where it evaporated; and the air's composition and profile in the sidecar. Built with Phase 7's export, from fields the stages already hold.

Cube maps (the user, 2026-11-10). Every map is written in either layout, chosen at export: equirectangular, and a cube map of six square faces. A cube map spends its texels evenly where the equirectangular map crowds them toward the poles: faces of 4,096 match the equator's detail of a 16,384-wide equirectangular map, exactly for the equi-angular cube map and within some 27 percent at the faces' centres for the standard one, in 101 million texels against 134 million, with no pole to pinch. Artists' tools and engines take cube maps natively.

- **Projection.** The standard cube map, gnomonic on each face, which every engine samples by direction, resampled from the fields. As an option the equi-angular cube map (EAC), whose texels fall on the simulation's own grid (ADR 0001): at the finishing resolution one texel is one cell, read without resampling, for a renderer's own shader.
- **Conventions.** Faces in the graphics APIs' order and orientation (+X, -X, +Y, -Y, +Z, -Z), the body's north pole on a stated axis with a choice of Y-up or Z-up, the prime meridian on a stated face. Or as six patches for a quad-sphere mesh, each face oriented as the grid's own so that its edges meet its neighbours'. The sidecar records the projection, convention, axes and face size.
- **Containers.** Six images per map (EXR or PNG); one image per map in a cross or strip layout; and the cube containers engines load directly (KTX2, DDS), with mipmaps filtered across the faces' edges.
- **Seams.** A face's edge texels agree with its neighbour's, so that filtering and mipmaps show no seam. Normals in object space for a cube map sampled by direction, or in each patch's tangent frame for the quad-sphere.
- **Resolution.** Faces to 8,192 in one file each, matching the 32,768-wide equirectangular map's equator; tiled per face above that.
- **Which maps.** Every map: height, albedo, materials, masks, climate and ice layers, the cloud decks and the emissive map. The rings' radial strip and the sidecar's tables have no cube form.

### 4.14 Figure and roundness

Added 2026-11-10 (the user); built in Phase 6R.

Every body is today a sphere: the grid, gravity, sunlight and the export assume it. The flattening of section 4.0 (Darwin and Radau's, to first order in the spin) is a derived number that nothing reads, and the export treats the ellipsoid datum as the mean radius.

**The figure.** A body that can flow takes the equilibrium figure of its spin, its tide and its interior: a flattened spheroid at a slow spin (Maclaurin's), stretching by degrees into three unequal axes past a critical spin (Jacobi's; Chandrasekhar 1969), and drawn out toward its parent where it is locked. One law gives Earth's flattening of 1/298, Saturn's 0.098, the three axes of Io and Mimas and a fast spinner's stretch. The spin is an input, as now. A layered interior needs a numerical solve (Tricarico 2014).

- **Output.** Three semi-axes and their orientation in the sidecar; the maps drawn on that figure, the height relative to it, the latitudes' convention stated. A renderer scales a sphere by three numbers: no mesh.
- **The stages reading it**, in a second step and by degrees: gravity over the figure, weaker at the long axis's ends; sunlight on a surface whose normal is not its radius; the cells' areas; the craters' scaling at the local gravity. A giant needs it: Saturn is a tenth flattened.
- **Haumea**, the test and an open question. Its occultation gave semi-axes of some 1,161, 852 and 513 km and a ring (Ortiz et al. 2017): its shortest axis 0.44 of its longest, where the estimates that took it for a homogeneous fluid gave some 0.52, and whether a layered Haumea stands in equilibrium is not settled (Dunham, Desch and Probst 2019). The preset tests the law's stretch and records its distance from the measured axes; nothing is pinned to them (principle 11).

**Roundness.** Whether a body ever rounded itself is derived, in place of the 400 km guide: the time its longest relief takes to relax under its own gravity, by the viscous law of F39 at the warmest its interior stood through its thermal history, against its age; and where it never warmed, its own weight's stress against its material's strength. Proteus is larger than Mimas and is not round: composition and thermal history decide it, not a radius. A body that would not have rounded itself gets the warning and is generated as a sphere all the same. An irregular shape is a record of the impacts that broke and carved the body and cannot be derived (non-goals).

### 4.15 Melt: magma seas, the first crust and the first shell

Added 2026-11-10 (the user); the present-day part with 5F; the first shell of an icy body with 5E and the first crust of a rocky one with Phase 6 (the user, 2026-11-19).

**Rock as a liquid.** The surface's liquid is today one of seven volatiles (water, carbon dioxide, methane, nitrogen, ammonia, sulfur dioxide, ethane), whichever of the inventory is liquid at the surface. Molten rock joins them as a kind of its own, since it is not a volatile of one composition: it melts over a range, from its solidus to its liquidus, so that a place holds a melt fraction and not a phase, and its vapour is not its own composition (sodium and potassium first, then silicon monoxide, oxygen, iron and magnesium; Schaefer and Fegley 2009).

- **The melt field.** The surface's temperature, from every source the climate already sums (starlight, tides, the interior's flux), against the crust's melting range gives the melt fraction at each place and time.
- **The relief.** Partly molten rock flows: its viscosity falls by orders of magnitude as the melt fraction crosses the range where its crystals lose contact, some 0.4 to 0.6. Relief relaxes by the law that relaxes an ice shell's (F39) at that viscosity: erased by degrees toward a pool, kept on the solid ground beyond it. The pool's level is a liquid's level set, as any sea's; its depth where the melt's profile meets the solidus.
- **The rock-vapour atmosphere.** The vapour stands in balance with the melt, thickest over the hottest, flows to the cold side and condenses there: the law of the frost-held atmospheres (Pluto's nitrogen, F258; Io's sulfur dioxide, F210) with rock's vapour pressures, and its own absorbers in the column (sodium, potassium, silicon monoxide). Its condensate, a mineral snow, is laid on the cold side as a material, and the pool is left the more refractory (Léger et al. 2011; Kite et al. 2016); the melt's low albedo from measurement (Essack et al. 2020).
- **The emissive map.** The surface's own light: its temperature's radiance in the visible, from some 800 K, at its material's emissivity. Magma seas, and also Io's lava lakes and a fresh flow on any body; and the visible deck's own light where no ground shows (section 4.16).
- **In-between.** A magma world by starlight and by tides (an Io pushed harder), with surfaces between Io's and theirs.
- **Checks (the user, 2026-11-10).** No body of the Solar System, but four hot rocky planets with measured phase curves stand along the path, each a point to meet and none to pin. LHS 3844b, a dark bare rock some 1,040 K on its dayside, which must not melt (Kreidberg et al. 2019). GJ 367b, dark and airless, most of its dayside molten by its authors' reckoning (Zhang et al. 2024). K2-141b, the magma worlds' test body as TRAPPIST-1e is the locked worlds': its dayside some 2,050 K, its nightside cold, no hot spot carried east and a hint of a thin rock-vapour air (Zieba et al. 2022), with models made for it (Nguyen et al. 2020). And Janssen (55 Cancri e), whose emission points to an air of carbon dioxide or monoxide over its magma and not rock vapour alone (Hu et al. 2024): the test of a magma sea under a deep air, with section 4.16. Io is the near end. Known and open: K2-141b reflects more than a lava's measured albedo allows, 0.28 against some 0.1.

**The first crust and the first shell (the user, 2026-11-19).** One law for every material: what a body's birth melted, what froze first and whether it floated, and whether its rock settled before its ocean froze. Each body starts from it in place of section 4.1's stated mean thickness and type, the least emergent part of the model.

- **What melted.** The heat a body took at its birth (its accretion's energy, the short-lived radionuclides by when and how fast it formed, its tides, a giant impact) against each of its materials' melting points: rock near 1,400 K, water ice at 273 K, lower with ammonia (176 K, the eutectic) or salts, and the high-pressure ices of a large moon. The melt fraction runs by degrees from an ocean through partial melt to none.
- **What froze first, and whether it floated.** A solid lighter than its liquid makes a lid, one heavier sinks: plagioclase floats on a small dry body's magma ocean (the Moon's anorthosite) and nothing floats on a large or wet one's (Elkins-Tanton 2008, 2012; the ocean the slower to crystallise under the air it degasses, Hamano et al. 2013, and the runaway of F260 to F262); ice floats on water, so an icy body's ocean freezes from its top into its first shell, and its high-pressure ice sinks to line a large moon's ocean floor.
- **The heat-producing elements (the user, 2026-11-20).** Potassium, thorium and uranium, with the rare earths and phosphorus, stay in the melt as it crystallises: they gather in a magma ocean's last liquid (the Moon's KREEP) and pass into a partial melt by their share. One incompatible tracer carries them through the body's history, into its first crust, into the basalts its mantle melts and, on a mobile lid, into its continents by the same law. Their heat sums into the heat flow by place, in place of today's one flux for the body, and their concentration stands in place of the stated magmatic provinces (F171, fitted on Mars). Where on the body the last liquid gathered (the Moon's nearside) stays with the pattern below. Checked against the measured global maps of the Moon's thorium (Lunar Prospector), Mars's potassium and thorium (Mars Odyssey) and Mercury's potassium, thorium and uranium (MESSENGER), each verified before it is cited.
- **Whether the rock settled.** Where the ocean lasted longer than its rock took to fall through it, the shell is clean ice and the rock a core (Ganymede); where it froze first, the rock stays in it as dirty ice; where nothing melted, the body keeps its accreted mixture, which only its impacts work (Callisto, Titan only partly sorted). The shell's dirt sets its density, its viscosity, its colour and what a crater digs up, in place of today's rule that renewed ice is clean (F126).
- **A shell of uneven density (the user, 2026-12-29).** No shell is equally dirty throughout. It floats, so it stands lower where it holds more rock: on one as thick as Titan's, 0.1% in density is some 90 m of height. This is to give large icy worlds the broad highs and lows they lack, for on them the ice's flow and the ocean's heat even out a shell's thickness. One law for every icy body gives its shell's rock by place from what put it there. Research comes first, on how much each cause can do: rock that settled unevenly, great impacts that stirred some in, ocean water that froze back as clean ice. Physics gives how much the density varies and over what distances, noise realises the rest (principle 16), and no pattern is fitted to a body. The height follows from flotation and from what the lid holds up. Rain, seas and sand then work on it through the body's history, and the shell's colour, stiffness and what a crater digs up read the same field. **Begun in M135 (F505; the user, 2027-01-01):** how high a shell floats by how cold its ice is, and by dirt that differs as Titan's measured heights have it, one pair of numbers for every body. What is left is what put the dirt there, in place of those two numbers, and that the shell's colour, its stiffness and what a crater digs up read the same pattern.
- **The ocean's freezing.** Water expands as it freezes, so a freezing ocean presses on its shell, cracks it and drives liquid out (Charon's smooth plains a candidate); rock shrinks as it freezes.
- **Not the pattern.** The cause of a hemispheric dichotomy is unsettled, and stays a stated field or a giant impact until a cause is modelled.
- **Checks.** The measured differentiation of the moons and dwarf planets by their moments of inertia from their gravity (Ganymede fully sorted, Callisto and Titan in part), the Moon's anorthosite, and an Earth-like with no flotation crust, all from one law. Every body's starting point moves with it, so every earlier gate is held again: the icy bodies' with 5E, the rocky bodies' with Phase 6.

### 4.16 Deep atmospheres: hycean worlds, sub-Neptunes and giants

Added 2026-11-10 (the user); built in Phase 6G.

As the air over a surface deepens, less of the ground shows, and past some depth none of it. Nothing switches. The ground's part in every map is weighed by the column's optical depth over it; the smallest crater already grows with the column's mass until none forms (section 4.5); and a surface stage whose result nothing can show is skipped by that measure alone (principle 17). Where the profile crosses no phase boundary at all, in a hydrogen envelope past its critical point, the body has no surface and the surface stages have nothing to run on: that is the body's physics, not a class.

- **The body.** A hydrogen and helium envelope as a layer in the mass-radius fit (Lopez and Fortney 2014): today mass and radius are fitted with iron, rock and ice, so that a sub-Neptune reads as an ice-rich body, and the column holds no hydrogen opacity. The interior's heat by mass and age, an input where it is unexplained (Jupiter radiates some 1.7 times the sunlight it absorbs, Uranus scarcely more than it absorbs).
- **The column.** The radiative-convective column of 5C to any depth, on an adiabat below, its base the interior's heat.
- **The decks.** Each condensable forms a deck where its saturation curve crosses the profile, its thickness and grain by the balance of mixing and settling (Ackerman and Marley 2001): ammonia, ammonium hydrosulfide and water on a Jupiter, methane on an ice giant, water on a temperate world, silicates and iron on a hot one. The highest deck of any depth is what is seen. The albedo classes of giants (Sudarsky et al. 2000) come out as stretches of one path through temperature.
- **The weather.** The model of section 4.7, with the interior's heat driving it from below: bands by the rotation and the Rhines scale, long-lived vortices where the shear holds them, a day and night on a locked giant with its hot spot carried east. A known limit: shallow models set the jets' number and width well, and the direction of a giant's equatorial jet is a known difficulty (Scott and Polvani 2008; Lian and Showman 2010); it matters little to a map and is recorded.
- **Colour, the part that is not first-principles.** What colours Jupiter's belts is not settled (Carlson et al. 2016 among the candidates), and the ice giants' blue is methane's absorption under hazes whose depth sets the hue (Irwin et al. 2022). Physics places the decks, bands and vortices; the chromophores and hazes are measured end-members in the material system, as Titan's tholin is, their amounts from fields where a law is known and stated where none is.
- **The in-between.** Hycean worlds (an ocean under a hydrogen air; Madhusudhan et al. 2021) and sub-Neptunes have no anchors: they are the interpolation between the terrestrial bodies and the four giants, which are the gate.
- **Stripped cores.** An envelope is lost to space through the body's life by the law that already takes an air (F261 to F263), the star's XUV by its mass and age: a sub-Neptune near its star ends a bare core, a super-Earth or a magma world (section 4.15), and one farther out keeps its envelope. The path between this section and the molten surfaces; the valley in the measured radii of small planets is its check (Fulton et al. 2017; Owen and Wu 2017, the core's own heat a second cause).
- **Steam worlds.** A wet body inside the runaway's limit (F260 to F262) holds its ocean in its air. Past water's critical point, 647 K and 221 bar, no sea's surface stands, as under a hydrogen envelope, and the ground under it is often molten (Hamano et al. 2013). Between an Earth-like, Venus and a hycean world.
- **Decks that shine.** A young giant and the hottest Jupiters glow by their own heat: the emissive map holds the visible deck's light as it holds the ground's (section 4.15).
- **The limit, derived (the user, 2026-11-10).** No fixed mass. A body burns its deuterium where its centre grows hot and dense enough, which its mass, its helium, its metals and its deuterium decide: half of it burned at some 13 Jupiter masses for the usual mix, a tenth at 11 for a metal-rich body and nine tenths at 16.3 for a metal-free one (Spiegel, Burrows and Milsom 2011). The share burned by the body's age is a derived node, from the interior's cooling that the envelope's heat already needs, and the warning comes by degrees with it. What the model then lacks is the fusion's heat while it burns; an old body past it has cooled as a giant cools. Past some 75 to 80 Jupiter masses hydrogen burns and the body is a star, the model's other input.
- **Outputs.** The cloud map set per deck (section 0); the sidecar states the pressure each map stands at, and where no ground shows the surface maps are not written.

### 4.17 Rings

Added 2026-11-10 (the user); built in Phase 6R.

A ring is a radial profile under one law: optical depth, grain size and composition against radius. Saturn's bright ice, Uranus's and Neptune's dark narrow rings, Jupiter's dust and a small body's ring (Chariklo, Haumea, Quaoar) are points on it. A ring is not derivable from its planet: its mass, its source (a broken icy moon, a rocky one, dust knocked off small moons) and its age are inputs, with the moons' masses and orbits.

- **Where.** Inside the Roche limit of its material's density a ring cannot gather into moons; outside it gathers by degrees, the limit a tendency and not a wall: Quaoar's ring stands at 7.4 of its radii, over twice its Roche limit (Morgado et al. 2023). Its spread from its mass and age by its own viscosity (Salmon et al. 2010).
- **What of.** Ice where ice lasts at the ring's temperature, rock otherwise; darkened and reddened by the dust that falls on it, by its exposure over its surface density (Cuzzi and Estrada 1998). What that says of a ring's age is contested, so the age is the input and the colour follows.
- **Structure from the moons.** A gap where a moon is embedded, by its Hill radius (Encke, Keeler); an edge at a strong resonance (the B ring's at Mimas's 2:1, the A ring's at Janus's 7:6); density and bending waves at the weaker ones (Goldreich and Tremaine 1982; Colwell et al. 2009); narrow rings held between shepherds; dust rings fed by small moons (Burns et al. 1999).
- **Fine structure.** Most of it has no known cause (the B ring's irregular structure, the C ring's plateaus). Principle 16 holds: physics places the edges, gaps, waves and materials, and noise realises the rest, its statistics from Cassini's occultation profiles and its strength by the optical depth, in the one noise pass.
- **Outputs.** A strip one pixel high along the radius: optical depth as linear float EXR, since it spans orders of magnitude; colour (the single-scattering albedo); and the share of the optical depth in grains near a wavelength's size, by which a renderer blends its phase functions, so that a dusty ring brightens when backlit and a ring of boulders dims. Inner and outer radii, the ring's plane and its grains' sizes in the sidecar.
- **Optional.** The ring's shadow in the planet's sunlight through its year (F234).

### 4.18 Starlight: none, other hosts, several hosts and a giant's light

Added 2026-11-10 (the user); built in Phase 6R. The sunlight law (F234) takes one star.

- **No star.** A rogue planet is the far end of the path along which a star dims to nothing, and every law must run there. Its air snows out onto its ground in the order of its gases' frost points, by the frost's laws of 5B; or under a deep hydrogen air the interior's heat keeps a liquid at its surface (Stevenson 1999), with section 4.16.
- **Hosts that are not stars** (the user, 2026-12-26). Brown dwarfs, white dwarfs, neutron stars and pulsars, black holes of a few suns or of millions, and worlds between the galaxies. A star's mass gives its light, size and colour (F1 to F3). These hosts need the two apart: a mass, which sets the orbit and the tides, and a light with a source of its own.
  - *Heat that fades.* Brown dwarfs, white dwarfs and neutron stars cool and dim with age (Phillips et al. 2020; Bédard et al. 2020). A world that is temperate now was far too hot when its host was young (Barnes and Heller 2013).
  - *Power thrown off.* A pulsar loses its spin as particles and hard light, which warm an air from high up and can strip it (Patruno and Kama 2017). Gas falling into a black hole shines while it lasts, some 100 million years in a galaxy's centre (Wada et al. 2019).
  - *Nothing.* A quiet black hole gives no light, and between the galaxies even the sky's own starlight is all but gone.
  - *A past.* A remnant was a star first. Its world may have come through the star's swelling and death, on an orbit widened by the mass it lost (Veras 2016), or have formed afterwards from the wreckage (Hansen et al. 2009).
  - *Estimates.* Where nothing is published the best estimate stands, and says that it is one (the user, 2026-12-26). Close to a supermassive black hole orbits run at hundreds of kilometres a second and gravity shifts the light itself (Schnittman 2019). There the model warns and does not follow.
  - *Impacts.* Done (M129, F478 to F482): the impactor model reads masses, orbits and ages and no light. What is left for this phase is to tell it where ice began about such a host, and when a host's death threw its belt inward.
- **Stars late in life** (the user, 2026-12-26). Subgiants, red giants and the short stages after them, as hosts today and not only as a remnant's past. A star older than its main sequence now only draws a warning. Published tracks follow one from its contraction to a white dwarf (Choi et al. 2016). A giant shines hundreds of times brighter than it did, and not for long. A world that is temperate beside one lay frozen for the billions of years before.
- **More than one host** (the user, 2026-12-26). Two, three, four or more, each of any kind: two suns, a white dwarf with a red giant (T Coronae Borealis), a pulsar with a white dwarf and a planet about both (PSR B1620-26). They stand in pairs within pairs, and the world circles one of them, a pair or all.
  - *Orbits.* The hosts a world circles give its year. About a pair, no orbit lasts closer in than some 2.4 to 3.6 times the pair's separation, the farther the more eccentric the pair, and about one host of a pair none lasts too far out (Holman and Wiegert 1999; for three hosts Mardling and Aarseth 2001). Where none would last the model warns.
  - *Age.* All are the same age, and the heaviest dies first. Hosts that could not be the same age draw a warning.
  - *Gas from one to another.* A giant's gas falling on a white dwarf shines in hard light and erupts now and then as a nova, at T Coronae Borealis about every 80 years (Hinkle et al. 2025). It is the light of falling gas, as at a black hole.
  - *Impacts.* The other hosts clear rubble from the orbits that do not last and stir the rest. The impactor model reads where rubble can last.
- **More than one light.** The sunlight is a sum over its sources through the cycle, each with its own colour, path and eclipses. Two suns: a circumbinary planet's seasons carry its year and its stars' period both. A moon of a giant: its star eclipsed by its parent each orbit, and its parent's reflected light and heat on the side that faces it. The ice's albedo under each source's colour (F250).

---

## 5. Signature features per reference body

Each line gives the process chain that produces the feature. These are the acceptance targets for the look of each preset, by mechanism rather than by geography.

| Body | Signature features | Process chain |
|---|---|---|
| Mercury | Caloris basin and antipodal terrain, smooth northern plains, lobate scarps cutting craters, bright rays, dark heavily cratered rest | Giant basin + flood plains + contraction scarps + space weathering |
| Venus | Uniform basaltic plains, scattered un-degraded craters, no craters below a few km, coronae, tessera highlands, long channels | Episodic resurfacing + dense-atmosphere filtering + plume features |
| Earth | Continents with shelves, young sharp ranges and old rounded ones, island arcs, hotspot chains, rift valleys, 30° deserts, equatorial rainforest, ice caps and snow lines, turquoise shelves | Mobile lid + seafloor age-depth + climate + fluvial and glacial erosion + sea-level fill |
| Moon | Nearside maria in basins, farside highlands, saturated craters, rays, ghost craters, wrinkle ridges | Crust dichotomy + basins + flooding + space weathering |
| Mars | Dichotomy, Tharsis rise with giant shields, Valles Marineris, Hellas with bright floor, Syrtis-type dark wind-swept highlands, bright dusty regions, polar layered caps, valley networks on old terrain | Dichotomy + plume loading + graben to canyon + aeolian dust + oxidation + cold traps |
| Io | Hundreds of paterae, no craters, black fresh flows whitening under frost, red plume rings, yellow mid-latitudes, steep isolated mountains | Extreme tidal heating + resurfacing rate + sulfur deposition + block tectonics |
| Europa | Global lineae, cycloids, bands, chaos, a few bright-rayed craters | Ice shell over ocean + tidal stress + salts + low surface age |
| Ganymede | Dark ancient cratered terrain beside bright grooved terrain, palimpsests | Ice shell + partial extensional resurfacing + viscous relaxation |
| Callisto | Uniform dense cratering, dark lag with bright crater rims, multi-ring Valhalla | Old ice surface + sublimation lag + basins |
| Enceladus | Bright snow everywhere, south polar fissures, young terrain there, cratered north | Focused tidal heating + plume fallout |
| Titan | Dark equatorial dune seas, bright highlands, polar methane seas skewed to one pole, few craters, fluvial networks | Methane cycle climate + tholin sand + aeolian + dense-atmosphere filtering |
| Triton | Cantaloupe terrain, south polar nitrogen cap with dark wind-aligned streaks, smooth plains | Diapir texture + cold trap + plume streaks along wind |
| Pluto | Bright nitrogen-ice basin with convective cells, dark equatorial tholin band, water-ice mountains, bladed terrain, nitrogen glaciers | Basin + volatile transport + tholin deposition + glacial flow |
| Ceres | Bright salt spots in crater floors, dark cratered surface | Brine cryovolcanism + old surface |
| Iapetus | Two-tone hemispheres, equatorial ridge | Thermal segregation + (ridge as an explicit feature) |
| Locked ocean world | Substellar open ocean, sea-ice belt at the terminator, nightside ice sheet with lobate land margins and calving coasts, convective cloud at the substellar point | Substellar insolation + sea-level fill + cold trap + glacial flow + sea ice |

Intermediate worlds are the point of the parameter model, but the reference set is how we know the model is right.

---

## 6. Scaling and validation suite

Run by `exogen validate` and in CI. Three layers.

**Scaling law tests** (unit tests against tabulated data): simple-complex transition and depth-diameter curves on the Moon, Mercury, Mars and Ganymede; maximum relief limits versus observed maxima (Olympus Mons 22 km, Everest 9 km, Maxwell 11 km, Io mountains 17 km); seafloor age-depth; Hadley edge latitude for Earth (about 30°) and single-cell for Venus and Titan; equilibrium and surface temperature for the reference set; tidal heating for Io and Europa within a factor of two of accepted values; locking times for the known locked moons below their ages.

**Statistical tests** on generated presets: crater size-frequency distributions on 4.0 Gyr highlands and 3.3 Gyr plains within 30% of the Neukum isochrons from 1 to 300 km; hypsometric curve shape (Earth and Mars bimodal, Venus unimodal); topographic power spectral slope between -2 and -3 across two decades (pure fractal noise fails this by being too uniform); albedo histogram comparison against published maps; latitudinal temperature profile against observed means.

**Cloud tests**: the dynamical core passes the standard shallow-water test cases on the sphere, including flow over a mountain (Williamson et al. 1992). Earth-like global cloud fraction between 0.60 and 0.72 with zonal maxima at the thermal equator and both storm tracks and minima in the subtropics (Rossow and Schiffer 1999); stratocumulus decks off cold subtropical west coasts; cyclone scale and spacing of a few thousand km. Mars-like winter polar hood and afternoon orographic cloud over the large shields. Venus-like superrotation under a complete deck. Titan-like winter polar hood. Locked ocean world substellar cloud shield for slow rotation that shifts east as the period shortens, compared against published circulation regimes (Yang, Cowan and Abbot 2013; Haqq-Misra et al. 2018).

**Boundary character tests**: sampled boundaries in each preset are measured for edge width in height and albedo and compared with the table in section 4.12. Shorelines resolve within one simulation cell. Lava and ice flow fronts step within one to two cells. Dust boundaries grade over at least ten cells. Ice margins over land have a sinuosity well above that of the climate isoline they started from. The locked ocean world shows each ice-edge type where its land-sea layout calls for it.

**Regression tests**: perceptual hashes of each preset's output at 1k so a change in one stage that alters another body's look is caught.

**Scope tests** (added 2026-11-10, each with its phase): the flattening of Earth (1/298), Mars, Jupiter (0.065) and Saturn (0.098) and the three axes of Io and Mimas from the figure's one law, Haumea's with its distance from the occultation's axes recorded; the roundness check on Proteus and Mimas. The atmosphere's profile against the US Standard Atmosphere, VIRA, Huygens's descent and the Galileo probe. The hot rocky planets' measured daysides and nightsides along one path (LHS 3844b, GJ 367b, K2-141b), and K2-141b's pool and vapour against its published models. The giants' decks, heat and jets against the four giants; the deuterium check half burned near 13 Jupiter masses at the usual mix; a sub-Neptune's envelope kept or lost along its distance from its star, against the valley in the measured radii; every law run at no sunlight. Saturn's rings' optical depth by radius against Cassini's occultations.

Reference inputs:

| Body | R km | ρ g/cm³ | g m/s² | P surface | T mean K |
|---|---|---|---|---|---|
| Mercury | 2440 | 5.43 | 3.70 | ~0 | 440 |
| Venus | 6052 | 5.24 | 8.87 | 92 bar | 737 |
| Earth | 6371 | 5.51 | 9.81 | 1.013 bar | 288 |
| Moon | 1737 | 3.34 | 1.62 | 0 | 250 |
| Mars | 3390 | 3.93 | 3.71 | 6 mbar | 210 |
| Io | 1822 | 3.53 | 1.80 | ~0 | 110 |
| Europa | 1561 | 3.01 | 1.31 | ~0 | 102 |
| Ganymede | 2634 | 1.94 | 1.43 | ~0 | 110 |
| Callisto | 2410 | 1.83 | 1.24 | ~0 | 134 |
| Titan | 2575 | 1.88 | 1.35 | 1.47 bar | 94 |
| Enceladus | 252 | 1.61 | 0.11 | 0 | 75 |
| Triton | 1353 | 2.06 | 0.78 | 14 µbar | 38 |
| Pluto | 1188 | 1.85 | 0.62 | 10 µbar | 44 |
| Ceres | 470 | 2.16 | 0.28 | 0 | 168 |
| Haumea | 798 (semi-axes some 1161 x 852 x 513) | 1.89 | 0.42 mean | 0 | under 50 |
| Jupiter | 69911 | 1.33 | 24.8 | none | 165 at 1 bar |
| Saturn | 58232 | 0.69 | 10.4 | none | 134 at 1 bar |
| Uranus | 25362 | 1.27 | 8.87 | none | 76 at 1 bar |
| Neptune | 24622 | 1.64 | 11.15 | none | 72 at 1 bar |

Public domain reference maps for side-by-side comparison in the developer harness: LOLA and LRO WAC (Moon), MOLA and Viking/MGS colour (Mars), MESSENGER MDIS (Mercury), Magellan (Venus), Galileo and Voyager (Jovian moons), Cassini ISS and RADAR (Saturnian moons), New Horizons LORRI/MVIC (Pluto), Dawn (Ceres).

---

## 7. UI specification

Single window, dockable panels, no splash, no decorative imagery. Visual reference: a scientific tool's property pane, with monospaced numeric fields and units in a column.

**Left: parameters.** Collapsible groups: Star, Orbit, Body, Interior, Rotation, Atmosphere, Volatiles, Tectonics, Volcanism, Cratering, Climate, Weather and clouds, Surface processes, Materials, Detail, Output. Each row: label, value field, unit, lock glyph, override marker. Derived rows are dimmed. Hover shows the derivation, its inputs and the reference. Multipliers sit at the top of each group. A search field filters rows. Expert mode toggle. Preset selector with "save as preset".

**Centre: preview.** Toggle between 2D equirectangular and globe. Channel selector: albedo, height, slope, roughness, specular, normal, composition layers, surface age, crust age, unit ID, temperature, precipitation, wind, clouds, masks. Lighting controls for the globe: sun direction, exposure, atmosphere scattering on or off, clouds on or off, height exaggeration. Preview resolution 1k with progressive refinement. A readout under the cursor gives latitude, longitude, height, unit, composition. A time scrubber under the preview runs from the start of the simulation to the present and shows the age in Gyr. Scrubbing shows the cached preview-resolution state at that keyframe. A "set as output epoch" action makes the full-resolution render start from it.

**Right: pipeline.** Ordered list of stages with enable toggles, status, elapsed time, cache state, "run to here" and "invalidate from here". Below it the plausibility panel: warnings with severity, explanation and the parameter they refer to.

**Bottom: diagnostics.** Log and progress. In-app plots: hypsometric curve, crater size-frequency against isochrons, latitudinal temperature and precipitation, albedo histogram. These serve both the user and validation.

**Copy rules.** Labels name the quantity and unit: "Surface pressure (bar)", "Crater density multiplier", "Surface age (Gyr)". Tooltips state the basis in one or two sentences with the reference. Warnings state the condition and the consequence: "Liquid N2 requested. Surface temperature 142 K exceeds the N2 boiling point at 1.2 bar (79 K). No liquid will form." No adjectives, no exclamation marks.

---

## 8. Technology stack

**Recommendation: Rust.** Engine crate, CLI crate, GUI crate with egui on wgpu.

- Compute: CPU first via rayon. Hot kernels (flow routing, stream power, crater stamping at high resolution, detail synthesis) get wgpu compute shaders later, which run on Vulkan, DX12, Metal and GL. CPU fallback stays mandatory.
- UI: egui with egui_dock for panels and egui_plot for the diagnostic plots. It is dense, immediate-mode and matches the technical look. Less polished than Qt for complex layout, acceptable for this UI.
- I/O: `image` for PNG/TIFF 16-bit, `exr` for OpenEXR, `serde` with TOML for projects, `toml` and `serde_json` for sidecars.
- Packaging: a single binary per platform. Windows first since that is the development machine; macOS and Linux follow at no extra architectural cost.
- Optional: PyO3 bindings for validation notebooks with numpy, scipy and matplotlib. No production code in Python.

Why not the alternatives:

- C++ with Vulkan and Dear ImGui would work and is the conventional studio-tool stack. It costs more in build system, memory safety and cross-platform packaging, with no capability gain for this project. Acceptable if you prefer it; the architecture is identical.
- Python with Qt would be the fastest to prototype and the hardest to ship and to make fast at 8k. It is the wrong production choice, but it is the right place for the Phase 0 equation checks.

---

## 9. Performance and resolution budget

| Cubesphere face F | Equirect equivalent | Cells | One f32 layer | Use |
|---|---|---|---|---|
| 256 | 1k | 0.4M | 1.6 MB | Coarse loop, preview |
| 512 | 2k | 1.6M | 6 MB | Coarse loop high |
| 1024 | 4k | 6.3M | 25 MB | Default finishing resolution |
| 2048 | 8k | 25M | 100 MB | High finishing resolution, 16 GB machines |
| 4096 | 16k | 100M | 400 MB | Detail synthesis only, tiled, never held whole |

Targets on a 4-core CPU without GPU: 1k preview under 10 s after a parameter change in a late stage; full 4k simulation under 5 minutes; 16k bake under 30 minutes. GPU paths aim for a 5 to 10x reduction on the erosion and detail stages. Implicit stream-power solvers keep erosion linear in cell count. Crater stamping cost is bounded because the production function's steepness makes the total crater area per size decade roughly constant.

Memory: default 4k simulation with 20 layers is about 500 MB. 8k is about 2 GB. Export tiles are 2048 x 2048 and streamed.

Keyframes: 90 steps at F=256 with the key layers at 16-bit precision is about 5 MB each, 450 MB for the full history, held in memory. At F=512 it is about 1.7 GB and goes to disk. The preview finishing pass per keyframe takes a few seconds and is cached.

Weather model: two layers at F=128 with about 60 model days of spin-up runs in under a minute on four cores; F=256 takes a few minutes. Each additional frame of a cloud sequence costs seconds.

---

## 10. Roadmap

Sizes are relative (S, M, L, XL). Each phase ends with a shippable generator for a world class and a validation gate that must pass.

Every phase and sub-phase is written the same way:

- **State:** Done, with the date its gate passed; Under way, with the date it began; or Planned.
- **Builds:** its scope, one item each; an item done ends with the findings that did it (their entries in docs/parameters.md).
- **Open:** what is left in it: known limitations to restore, items moved to another phase, decisions still to take.
- **Tried, not kept:** where a phase has them, the approaches tried and dropped, so that they are not proposed again.
- **Gate**, **Presets** and **Report**, the phase report that tells how each milestone went.

The roadmap holds the plan and what is left of it; each milestone's numbers, tries and findings are in the phase reports (docs/phase-reports/). A gate passed is marked in its State in the gate's own commit, and the README's Status table follows it, a test holding the two together (the user, 2026-11-19).

### Phase 0: research spikes and decisions (M)

**State:** Done.

**Builds:**
- Confirm the stack with a spike: cubesphere grid with neighbour tables, resampling to equirectangular, one layer rendered in egui with wgpu.
- Parameter graph specification as a document: every node, unit, derivation and reference.
- Re-check every number in section 4 against its source; record the values in a constants file with citations.
- Crater scaling spike in a notebook: implement the production function, Pi-scaling and morphology laws; plot against lunar and Martian crater databases (Head et al. 2010, Robbins and Hynek 2012).
- Climate spike in a notebook: 2D energy balance with Held-Hou circulation; check Earth, Mars, Venus and a locked case.
- Architecture decision records for grid, time model, caching, determinism.

**Gate:** spikes reproduce the published curves; decisions recorded.

**Report:** [phase-0.md](docs/phase-reports/phase-0.md).

### Phase 1: foundation (L)

**State:** Done.

**Builds:**
- Core crate: parameter graph with derive, set, multipliers, plausibility rules and tests.
- Grid, layered fields, tiling, caching, hashing.
- Stage runner with the coarse-loop and finishing-pass structure, initially with a single placeholder terrain stage (spherical harmonics plus noise).
- Export: height EXR and PNG, albedo PNG, sidecar.
- CLI: render, derive, validate (empty), preset list.
- App: parameter panel, 2D preview, globe without atmosphere, pipeline panel, log.
- Keyframe storage for the coarse loop and a time scrubber over it.
- Determinism test across runs.

**Gate:** a project file round-trips; the same seed produces identical output twice; derived values for the reference bodies match the Phase 0 tables; scrubbing the timeline shows the placeholder terrain changing step by step.

**Report:** [phase-1.md](docs/phase-reports/phase-1.md).

### Phase 2: airless cratered worlds (L)

**State:** Done.

**Builds:**
- Production functions, chronology, flux history.
- Impactor-to-crater scaling, morphology classes, ejecta, rays, secondaries, oblique forms.
- Time-integrated emplacement in the loop and statistical emplacement in the finishing pass with pre-degradation.
- Surface age field, diffusion, infill, space weathering, regolith roughness.
- Primordial crust with dichotomy and isostasy.
- Materials: end-member library, colour integration, maturity, and the surface composition controls (bedrock, regolith mix, custom end-members).
- Preview-resolution finishing pass per keyframe so the scrubber shows the crater population at any age. Output epoch parameter.

**Gate:** statistical tests of section 6 for crater SFD, depth-diameter and power spectral slope pass on the Moon preset; a 1,500 km and a 6,000 km body produced from the same inputs differ in crater morphology as the scaling laws predict.

**Presets:** Moon, Mercury without scarps, Callisto without relaxation.

**Report:** [phase-2.md](docs/phase-reports/phase-2.md).

### Phase 3: interior, volcanism, stagnant and episodic lid (L)

**State:** Done.

**Builds:**
- Heat budget through time, lithosphere, relief limit, magma budget.
- Contraction scarps. Plume rises with loading stress, radial graben, canyon growth, concentric ridges.
- Shields, calderas, stratovolcanoes, flood basalts by topographic fill, ghost craters, wrinkle ridges, channels.
- Episodic resurfacing with retained tessera, coronae, domes.
- Io regime with sulfur and SO2 materials and block mountains.
- Eccentricity history curve driving tidal heating through the loop.

**Gate:** Mars preset produces a rise, a canyon system and giant shields consistent with the relief limit; Venus preset crater population is sparse and uniform; Io preset has no craters and hundreds of paterae.

**Presets:** Mercury complete, Moon with maria, Venus, Io, Mars without atmosphere.

**Report:** [phase-3.md](docs/phase-reports/phase-3.md).

### Phase 4: ice worlds (L)

**State:** Done.

**Builds:**
- Composition from density, ice shell thickness, relaxation viscosity.
- Tidal stress field, lineae, cycloids, bands, chaos, grooved terrain, focused polar heating.
- Viscous relaxation of craters, palimpsests, sublimation lag.
- Cryovolcanism, plume fallout, salt deposits.
- Hemispheric asymmetry and thermal segregation for locked moons.
- Ice and salt end-members.

**Gate:** Ganymede preset shows two terrains with a crater density contrast; Europa preset crack orientations follow the tidal stress field; relaxation removes large craters first.

**Presets:** Europa, Ganymede, Callisto complete, Enceladus, Ceres, Pluto and Triton without a volatile cycle.

**Report:** [phase-4.md](docs/phase-reports/phase-4.md).

### Phase 4F: fidelity of the base (L)

**State:** Done 2026-10-31, its gate passed and its audit closed, in 140 milestones.

Added after the Phase 4 reviews (2026-10-12): the physics of Phases 1 to 4 produced diagrams of itself, idealized shapes with one-cell contacts and flat units, and a later texturing pass cannot invent the variation the processes never made. Principle 12 applied to every existing stage before Phase 5, with Enceladus, the Moon and Io as the test bodies.

**Builds:**
- A structured substrate: fractal relief from the unresolved crater population, growing with surface age to saturation with the spectrum the crater scaling gives, under every resolved feature; tectonic fabric; a smooth multi-scale filter in place of the box pyramid (which left block artefacts in renewed floors).
- Features from fields, not shapes: the focused heating as a heat-flux field with convective structure, renewed terrain as a threshold on strain and strength, lane widths and polar folds from local fields rather than global sinusoids.
- Contacts as processes: floods fill to a level over the rough substrate and embay it; gardening and ejecta mix materials across contacts; talus and creep soften scarps at the angle of repose; flexure spreads loads; Io's flows and plume deposits spread by rules of thickness and distance rather than stamps.
- Fabric inside units: stripe ridge sets, ropy terrain between them, hummocky and lobate ejecta, groove sets of varied spacing, each from its process with variation in its inputs.
- Material variation within units from the mixing fields rather than one colour per unit.
- The earlier phases under the same scrutiny (agreed 2026-10-14): the features of Phases 2 and 3 revisited under principles 12 to 15 with Mars, Venus and Mercury beside the Moon and Io, and the switches in the derivation graph and the stages audited against principle 15 (docs/audit-principles.md, the audit's list). Compression one process along the strain field the lid's loads, its contraction and its dichotomy set up: wrinkle ridges and lobate scarps (F154 to F160); no preset's lid shortens past 3.2 percent, far from a mountain belt.

**Open:**
- Mountain belts, which need a push that goes on after the lid breaks (audit M42): Venus's round Lakshmi Planum moved to Phase 6, Mars's Thaumasia highlands to 5F.
- The fidelity items moved to 5E, and Io's activity on the general pipeline to 5F (audit S3).

**Gate:** on crops of the three test bodies, no feature shows an analytic outline, a one-cell contact or a single-scale repetition; the Moon's maria embay the highlands and mix across the contact; Enceladus's polar terrains and sulci read as terrain, not shapes; Io's flows and deposits grade into their surroundings.

**Report:** [phase-4.md](docs/phase-reports/phase-4.md).

### Phase 5: atmosphere, climate, volatiles and erosion (XL)

**State:** Under way since 2026-10-31.

Planned on 2026-10-31, after Phase 4F's close: climate first, the weather model last, each sub-phase with its own gate and review, as Phase 4F ran. Mars, Titan and Pluto are the test bodies for the look, as the Moon, Io and Enceladus were for Phase 4F; an Earth-like and a tidally locked ocean world give the climate its numbers. Principles 11 to 15 hold for every new process: one process on every body, nothing pinned to a reference body, and features that come and go by degrees along the paths between bodies, with sweep tests. Principle 16's noise waits for its own pass over every body, Phase 6N. The parameter graph already held the zero-dimensional climate of Phase 1 (the mean surface temperature by the grey greenhouse, the Hadley edge, the lapse rate, sea level, the frost points); the phase builds the stages that turn it into fields and let the fields shape the surface.

**Gate of the phase:** every sub-phase's gate, held again at the close on fresh renders of every preset.

**Presets:** Mars complete, Titan, Pluto complete, an Earth-like with simple continents from the primordial crust stage, a tidally locked eyeball world, and an early-wet Mars that dries out along its pressure history; with 5F, K2-141b, the magma worlds' test body.

**Report:** [phase-5.md](docs/phase-reports/phase-5.md).

#### 5A: Climate on every body

**State:** Done 2026-10-31, its review passed.

**Builds:**
- Insolation for any rotation state from one integral of the star's path across the body's sky: a fast rotator's seasons by obliquity and eccentricity, a body locked to its star centred on the substellar point, a spin-orbit resonance's hot longitudes (Mercury's), and a moon's seasons by its planet's obliquity. Done: F234.
- A two-dimensional diffusive energy balance on the coarse cubesphere (North 1975): heat capacity by surface type, outgoing radiation through the greenhouse optical depth, horizontal transport scaled by pressure and rotation (Williams and Kasting 1997), the ice-albedo feedback, ocean heat transport where seas exist; on an airless body the same balance without transport, with the day and night its thermal inertia sets. Done: F235; its cycle revised in 5B, the transport answering the seasons through the air over each place, a share of it through the sea's water (F245, the user, 2026-11-01).
- The days and the seasons through the year. Done: F236.
- Temperature downscaled to the fine grid by the lapse rate, slope and aspect (section 4.12). Done: F237.
- The spin's history from its present state (the user, 2026-10-31): the present rotation period and obliquity are inputs, measured, and the history leading to them is derived from the tides, the primary's and the largest satellite's, the planet's spin and the satellite's orbit trading angular momentum (a binary pair locking each other); a held spin, locked or in a resonance (Mercury's 3:2), brought there from the spin the body was born with, a free spin run back from today; the plausibility rules flag a present state the history cannot reach, and no preset pins its rotation (principle 11). The history feeds the despinning's stress (audit M27) and the climate through time. Done: F238.

**Open:**
- The atmosphere's thermal tides (Venus's slow retrograde spin, Correia and Laskar 2001; Leconte et al. 2015) wait on the heating profile the weather model gives (5G).
- The climate through the loop's history moved to 5B (the user, 2026-10-31).

**Gate:** an Earth-like at 1 AU around a G2V star within 5 K of Earth's global mean temperature, its Hadley edge between 25 and 35°; Mars's, Venus's and Titan's mean temperatures; the Moon's and Mercury's day, night and polar temperatures against Diviner's and MESSENGER's.

#### 5B: Volatiles

**State:** Done 2026-11-02, its gate passed (the user).

**Builds:**
- Phase states per species at the local temperature and pressure; the atmosphere's main volatile condensing on the cold ground through its seasons, its pressure following its caps. Done: F239.
- Sea level from the inventory on the hypsometry: a connected ocean by default, priority-flood lakes with a volume budget as an option.
- Cold traps where a species stays below its frost point, the permanently shadowed craters at the Moon's and Mercury's poles among them. Done: F240, F243.
- Caps from the traps and the inventory, never placed: polar at low obliquity, equatorial above about 54°, the night side of a body locked to its star; the inventory's ices' and the frost's own gas's; the seasonal caps as an exported state, the cryosphere's maps (docs/adr/0006). Done: F241, F242, F246, F252, F253.
- Sea ice on the liquid's freezing isoline, with a marginal zone of floes; the sea's heat and the seasons' air; the working liquid at the warmest place and ice under its star's light, the locked ocean world as TRAPPIST-1e against the THAI comparison; the ice's edge between the cycle's places. Done: F244, F245, F249, F250, F251.
- The cycle by longitude for every spinning body (the user, 2026-11-01): a fast spinner's places by latitude and longitude, so that its seasonal ices follow its land, its enclosed seas and its heights and its traps hold their longitudes (Pluto's basin); its windows' crossings; a sea's mixed layer no deeper than the sea, its shelves freezing first. Done: F254, F255.
- One temperature for every stage (moved from 5A): the ice stage's lag and frost read the climate's balance at their own albedo where their slopes face, Io's frost its vapour pressure through the cycle's days and seasons. Done: F256.
- The frost's energy albedo apart from its colour (the cryosphere review's third item, 2026-11-01), carbon dioxide's at the measured broadband albedo of Mars's seasonal caps; nitrogen frost's emissivity; the ground without its seasons' ice. Done: F247, F248, F257.
- Volatile transport between traps over the history: the caps as the air's reservoir, run in the year and laid again in the traps of the year they hold, Pluto's nitrogen in its great basins near its equator at its measured perihelion; their gathering through the body's age as the seasons turn, Mars's water to its north pole. Done: F258, F259.
- The pressure at its season, tried and kept as a check, not an input (from F258): where the frost buffers the air, the air at a season is what the frost's balance holds it at, whatever the gas's whole mass; Pluto's July 2015 pressure (Hinson et al. 2017) tests its ice's energy balance with the volatile transport. The year's mean stays the input.
- The climate through the body's life (moved from 5A, the user, 2026-10-31): the star's light through its life (Baraffe et al. 2015) and the runaway greenhouse's epoch (Kopparapu et al. 2014), its XUV by its mass, the water a runaway loses to space, the air lost to space (Mars's measured non-thermal escape on every body, the user, 2026-11-02) and outgassed at the yield that balances its loss today (the user, 2026-11-02: a simple rule fitting every body roughly), the climate under the air's history by F293's greenhouse. Done: F260 to F264, F293.

**Open:**
- With the history (the user, 2026-11-01): the air's transport, its heat and its exchange with the ground following the pressure its escape and its frost leave it; a thin atmosphere's collapse onto a locked night side; the caps laid through the obliquity's cycles, so that Mars's water stands at its poles and its carbon dioxide in the south (Guo et al. 2010's albedo law tried and set aside until then: laid at once, all of Mars's water went south after its carbon dioxide).
- Moved to 5E: the caps' exchange with the air at their own heights (the user, 2026-11-02); the lag's sublimation through the day; the obliquity's swing in the ices' gathering, with the lag.
- Moved to 5D: the frost's ageing; Mars's carbon dioxide's south with its frost's brightening and dust; a melt's gases by its mantle's redox and the carbonate stores.
- Moved to 5F: Io's frost to its coldest ground (the user, 2026-11-02); Io's water lost beside Mars's (audit S2, S3).

**Gate:** the locked ocean world's sea-ice edge on the freezing isoline; Mars's residual caps where its temperatures put them, its water ice at its north pole and its carbon dioxide wherever its frost's balance holds it, north, south or both, the south's cleaner and brightening frost deciding it with 5D's dust (the user, 2026-11-02: the physics able to give either, not the south required); Pluto's nitrogen gathered in its basin.

#### 5C: Water and ice at work

**State:** Done 2026-12-21. The [gate review](docs/phase-reports/phase-5.md#phase-5c-gate-review) passed after M120 (F450).

Its items run in the order they stand, each reading those before it.

**Builds:**
- The climatological wind field: the surface wind at each place through its year from the pressure the air's temperatures and the body's spin lay out (the cells to the Held and Hou reach, the eddies' belts past them at the Rhines scale), turned across the isobars by the ground's drag and as strong as the atmosphere's heat engine works against the ground; the eddies' belts at their own wind; the drag reading each place's wind through the weather, the friction layer re-anchored on Earth's measured friction rates. Done: F267, F285, F383 to F385. The jets aloft wait for the weather model (5G).
- Moisture: the working liquid's vapour over each place through its year, evaporated from the open sea and the wet land at each place's own wind, carried by the wind, the eddies and the overturning (Frierson et al. 2007; Siler, Roe and Armour 2018), rained out as the column nears saturation (Bretherton et al. 2004), the land's bucket shedding the rest by Budyko's curve; the wet ground's latent heat; the surface layer's stability; the moisture spun up until it balances; Penman's potential over land; the rain over the relief at the finish's scale, the rain shadows. Done: F268 to F270, F318, F319, F373 to F382.
- The ground's own budget: the sunlight split by the sun's height between the air and the ground, each keeping its own radiation; Penman and Monteith's drying under the air's deficit; the frost's gas snowing out of its air. Done: F303 to F309.
- The air's radiation: a greenhouse that holds for a thick cold carbon dioxide atmosphere (the user, 2026-11-06); the air's spectrum, water's bands, the gases' collisions and Titan's haze's anti-greenhouse; the radiative-convective column on every body, its profile from its own air, Venus's sulfuric deck where its acid condenses (the user chose a coarser model holding the bulk of the airs' effects, 2026-11-12). Done: F293, F295, F298, F323 to F330.
- The snowpack (the user, 2026-11-01): snow the moisture brings, lying on the land through its seasons, holding the ground at its melting point while it melts, falling on its own cell's rain, run on the terrain's own heights. Done: F271, F273, F290, and for any liquid, by its heat and into its air, F486 and F487. Titan's methane never freezes under its nitrogen (F486).
- The seas' currents and the ice's drift (the user, 2026-11-01): gyres from the wind's curl by Stommel's balance, the diffusion keeping the share the wind does not drive (the user, 2026-11-03); the ice's free drift with Hibler's strength; snow on the sea's ice, the year run until its ice settles, the ice carried ahead toward its balance; the sea's Ekman overturning under its trades, by its own warmth. Done: F272, F276, F320 to F322, F386 to F388, F390, F477.
- The ices' and the caps' edges drawn between the places and through the cycle: a window's ends within their steps, the frost's last step, the caps' true distance and their margins, a working liquid's ice where its own ground keeps it frozen, the places' fields read between them without ringing, the sea's ice at the guide's edge and where it meets a coast; the continents' outline on the finish's cells; the snapshot's phase. Done: F266, F274, F275, F280, F282 to F284, F286 to F289, F291, F292, F315 to F317, F389.
- The liquid apart from its ground in the maps: the ground's own colour under its liquid, the snapshot, the shaded preview over the liquid's surface (docs/adr/0007). Done: F310 to F312.
- Earlier stages mended on the way: a shield's flanks shedding no more than they hold, a basin's crust continuous across its rim and a mega-basin's burial of the ground it leaves. Done: F265, F313, F314.
- Rivers and lakes follow the same downhill paths in the coarse history and the finish (F277 to F279, F445, F449, F450). A lake stands where inflow balances its surface losses. Sediment is deposited by volume and the crust rebounds over its flexural wavelength.
- The regional lid (the user, 2026-11-06): a rock lid of regions, each maturing, breaking and giving the mantle its cold by its own share; each place under its own region's lid; the tesserae older than their plains, their fabric from their own window; each plains filled to its own spill point and its own level. Done: F296, F297, F299 to F302.
- The water clouds (the user's choice as M65 began): by place and season from their own air, their water the air's adiabatic water, their light and infrared by their optical depth and their tops (Slingo 1987; Wood and Bretherton 2006), checked against ISCCP and CERES by latitude and by the rain; each year under its own clouds; the column's Earth profile; the polar night's inversion and a sea's ice in two states under them; the air aloft at the cell's stability; the low cloud by saturation over the liquid; ice clouds of a cold night; the free air a locked world's day reads (Matsuno 1966, Gill 1980). Done: F331 to F372, F391 to F399. The finish runs under its own clouds (the user, 2026-11-19). Done: F402.
- The finish's time (the user, 2026-11-18): the year's places side by side, the currents on the step's end, a draft's climate for iterating (40 years, 3 years under its own clouds; the user, 2026-11-19). Done: M84, F400, F401, F403.
- The sea's floor (the user, 2026-11-09), with the loop's erosion through the history: the ground under a liquid that has long stood reworked as the liquid stands on it: sediment its rivers bring and its own settling laid over its floor, burying its craters and its fine relief by the time it has stood there; a deep liquid keeping from its floor the small impactors that break up in it; its shores worn by its waves into shelves and cliffs by the wind's fetch, its rivers' deltas carried along its coasts by its waves the further the stronger they run, so that a coast its waves work hard keeps a continuous shelf and a calm sea its rivers' lobes (the user, 2026-11-21: the deltas jut from the coasts as nodes). One process on every body with a lasting liquid, Titan's seas among them. The Earth-like's floors are renewed by Phase 6's plates besides. In milestones: the liquid through the history and what it keeps from its floor (Done: F411, F412); the rivers' sediment on the floor, the finish's span's (Done: F413 to F415); the maps by shares, not cells (the user, 2026-11-21: a coast, a lake, a cap or a frost line drawn cell by cell where the ground's relief at a cell's scale crosses its threshold speckles; Done: F416, F417); the maps agree at every margin (the user, 2026-11-22: every map an engine composes with the others drawn alike, the height, the albedo and the water, the lakes, the rivers, the climate's on the finer grid, each pixel its footprint's mean, the height's its greater side's, no lake on the caps' ice; Done: F418 to F426); a cap's margins by its own mass balance on the finer grid, its outline over the terrain where its places' smooth contour drew a blob (the user's choice, 2026-11-22; Done: F427); the lakes, their extent and their margins over near-flat floors (the user's order, 2026-11-23; found: basins and pits the terrain's drainage never integrated, filled in a wet climate, and Titan's even rain; the sea poured from the lowest ground, tried, not kept, the user's choice, Titan's seas standing at one level); the shores: the waves by the wind's fetch and its time blowing from one way, their height exceeded 12 hours a year and the depth of closure it gives (Done: F428), the rivers' deltas carried along the coasts by their waves, a cuspate delta under them where the river's load is less than the most they carry away, its own lobe where more (Done: F429); the cliffs and the platforms the waves cut, the shore's retreat by its rock's strength (Done: F430; under the sea at its one level each coast's platform widens to where its waves no longer cut its toe, some hundreds of metres in loose ground and none in the crust's rock, below the cells: context for the detail pass, the user's choice, 2026-11-24); the shelves and the terraces kilometres wide the sea cuts as its level moves through the history, with the loop's erosion, and the rocks between loose ground and the crust's with 5D's weathering.
- The loop's erosion: the stream power in the coarse loop against the tectonics' uplift under the climate's history, run on whatever early climate the physics gives, wet or not (staged, the user, 2026-11-04 and 2026-11-06). Done on every lid but a mobile one: the rivers through the history under the year on the loop's first ground (F437; the user's choices, 2026-11-26: one year at the loop's start, a mobile lid's rivers waiting for Phase 6's plates). Its speed (M110, the user, 2026-11-27): Titan's draft 15 minutes alone where 24, every map as before; the loop's year and the finish's search with the ground left. The history's curves read by the loop's year (M115, F445): each epoch samples the star's luminosity, the bulk-gas condensation-capped pressure, the volatile inventory, the rotation period, the eccentricity and the heat flux, re-solving the coupled year only on entering a wet era or on large shifts in pressure, luminosity or mean temperature; nonlinear stream power (n = 2, m = 1) scaled across bodies by (rho g / S_c)^2; volcanism routing over bedrock plus regolith and burying covered sediment; fine-grid fossil fluvial erosion at the close of a past wet era so older highlands carry resolved valley networks while younger shields and craters stay crisp on top; emergent Early-wet Mars preset (1.25 AU, Mars's present-day inputs; Mars itself stays frozen and dry across 4.52 Gyr under the cloud-free radiative column).
- Glacial flow and erosion by shallow ice: ice sheets, valley glaciers, calving fronts and shelves; the same code for nitrogen and carbon dioxide glaciers, a collapsed atmosphere's frost flowing back from its night side to the day side that sublimes it (Turbet et al. 2017; the user, 2026-11-01); sea glaciers, sea ice too thick for its year's melt spreading under its own weight (Goodman and Pierrehumbert 2003), so that TRAPPIST-1e's night's ice flows to its day and melts there. Done: F446, M116 (temperature-dependent Glen rheology, 2D spherical Shallow Shelf Approximation with exact spherical hoop strain and partial-sea coastline continuity, and coupled asynchronous perennial sea-ice equilibration); F447, M117 (grounded backward-Euler M-matrix Shallow-Ice Approximation across H2O/CO2/N2/CH4/NH3 with Rayleigh-Nusselt basal convection, Oerlemans ice-surface lapse-rate PDD balance, lobate valley margins over land, Bassis and Walker calving fronts at open coasts, buttressed floating ice shelves over perennial sea ice, and Herman et al. 2015 warm-based glacial troughs, fjords and mass-conserving moraines); F474, M128 (each step implicit in the ice's surface, an ice off the air growing by its own height); F476, M128 (what a glacier grinds off carried on by the rivers or built out in fans, its troughs no deeper than their water climbs out of).
- Mass wasting and creep (audit W4), with the scarps' wear and the lowlands' sediments (audit T5). Done in F448.
- Titan's transport (the user, 2026-11-03): under the transport's cap (F33) its air stands all but isothermal, 0.1 K from equator to pole where Cassini measured some 3 K; the fix by degrees with the spin and the air's mass, no regime switched, keeping a locked world's efficient transport between its day and night.
- The methane cycle on Titan: its loop held to its ground's energy (F318), its sea's ice (F320, F321); its evaporation by its ground's own energy, its rain within its GCMs' 5 to 45 kg/m² a year; its lakes with it, 27% of its land where its rain falls evenly over a near-flat plain (M103); then the loop's erosion on Titan. The working liquid's cycle, nothing in it Titan's alone, Titan its second anchor some 190 K from the Earth's; a world with a sea of ammonia or carbon dioxide run through it, its budgets closed (the user, 2026-11-24). Done: its air rains by the sunlight its ground absorbs, Titan's air as Huygens found it, its rain over its summer pole and its north (F431); ammonia its own liquid, the ammonia world run through the cycle (F432); the lakes in the year where its runoff reaches no sea, its buckets' floor giving nothing back, its lakes giving their air Penman's, a flooded place's gain spilling to its neighbours (the user's choice, 2026-11-24; F433). Its contrast from equator to poles stays some 1 K, where 2 to 3 is measured, its ground's latent heat under its stable air small however wet. Its column as Huygens measured it and its ground's step settled at its end (F441 to F444, M113): its year's mean air 94.7 K, its evaporation's latent heat 0.31 W/m², within the 0.35 its ground absorbs (M65's shortfall restored). Its runoff down its own ground (F434): its year's lakes where its finish's stand, its rain 7.5 kg/m² a year on its draft, 22.5 in its year without the ground's shape, which its year's checks read. Its rain soaking into its ground and flowing through it, its lakes standing where its table meets its surface, its ground giving its air from its table (F435, F436): its lakes, which stood over a third to three fifths of its land poleward of 50 degrees, with its sea 16.4 percent of its area north of 50 degrees, where its liquid covers some 12 percent of it (Birch, Hayes and Perron 2025), 1.9 percent within 30 degrees of its equator, and 38 percent of its land south of 50 degrees, where its liquid covers 0.3 percent of the area; under its column (M113) its sea and lakes 22.9 percent of its area north of 50 degrees, 1.5 within 30, its lakes 17.8 percent of its land south of 50.
- Every liquid's sea (the user, 2026-11-24): the sea's heat, its ice and the ice's brightness by its own liquid's constants, where today they are water's alone; an ice denser than its liquid sinking (methane's, ammonia's, carbon dioxide's, nitrogen's, ethane's and sulfur dioxide's all are), water's floating. The seas of Phase 9's presets stand on it; the other liquids' clouds wait on 5G. A body with a sea in its year reads its runoff as its sea's (F433): where a sea joins it, its runoff reaches the sea only from the ground that drains to it, its closed basins' lakes in the year. Done: the runoff down the ground to the sea or to a lake on every body, the liquid whose sea the year does not run standing in it as a lake of the finish's extent (F434; the user's order, 2026-11-24: the runoff first, then the infiltration, then the loop's erosion on Titan). Snow does not lie on an open sea or lake of a liquid whose ice sinks (F487). The sea's heat and its ice wait until Phase 9's presets need them (the user, 2026-11-24).
- The infiltration and the ground's flow (the user, 2026-11-24): the rain that soaks into the ground and runs through it to the lows, the water table where it meets the surface standing as lakes and seeping into rivers; on every body, as the GCMs' land models carry it on Titan (Lora et al. 2019) and as groundwater on Earth. Titan's lakes a tenth of the area the radar had imaged poleward of 55° north and under half a percent south (Hayes et al. 2008 and 2011; some 12 percent of all of it from 50 to 90 degrees north and 0.3 in the south, Birch, Hayes and Perron 2025), where its finish's stand at a third to three fifths poleward of 50 degrees; the Earth-like's 14 percent of its land, where Earth's lakes cover 3.7 percent of its land free of ice (Verpoorter et al. 2014). Done: the liquid in the ground, soaking in, flowing by Darcy's law through a ground of its kind's measured permeability and the crust's below, read at its own gravity, to where its table meets the surface, the lakes standing there (F435; the user's choice, 2026-11-25: the crust's depth law by gravity); the ground giving its air from its table near the surface (F436; the user's choice, 2026-11-25: in this milestone, the sink that sets the lakes' total). Titan's sea and lakes 16.4 percent of its area north of 50 degrees, its lakes 38 percent of its land south of 50 (its southern summer's sharper sun not apart in its year); the Earth-like's 14.6, its lakes its terrain's undrained hollows filled by its wet climate (M103), which the loop's erosion would integrate. Then the loop's erosion on Titan.
- The column's profile exported (the user, 2026-11-19: the column's work before anything else): tables by height in the sidecar, the body's mean and its warmest and coldest tenths (section 4.13). Done: F404.
- Earth's air aloft traced (the user, 2026-11-20: the column's remaining parts in turn): its convection lifted its surface air undilute and now entrains (Romps 2016); each level balanced over its own halves of the layers about it, where the stratosphere's levels alternated undamped. Done: F405, F406.
- A thick air's own profile: over its adiabat its own radiative zone, the semi-grey equilibrium of its own sunlight and infrared depths, where Venus's stood at F293's skin; its deck's heating with it (after Robinson and Catling 2012). Done: F407.
- The column with no ground assumed (for Phase 6G): its base taking up an interior's heat at any depth, a ground or the deep air on its adiabat; every species of its air but its bulk gas condensing along its adiabat as water does. Done: F408. A giant's hydrogen opacity and envelope wait on 6G.
- Every other condensable's clouds: each deck where it saturates along the air's own profile, by the balance of its mixing and its grains' settling (Ackerman and Marley 2001), a diagnostic in the sidecar's tables, not the column's radiation, a full cover's upper bound until the weather's cover (the user, 2026-11-20). Done: F409. Its radiation with its cover in 5G; Venus's sulfuric deck mixed in its thick air's mass since M65, and the bulk gas's own clouds (Mars's carbon dioxide in its polar night), with it.
- The clouds' sky on the column's own air (the user, 2026-11-20): its levels' temperatures the column's own profile, what its convection and its radiation hold, where its convection's adiabat alone stood 1 to 4 K under it aloft; its tropopause where that air comes down to its skin or its lapse slows under a fifth of its dry adiabat's, whichever is the lower. Done: F410.

**Open:**
- Earth's sea ice under its own clouds wider than under the stated law (0.093 of the body where 0.069; in its draft 0.079 since M93's column, its air aloft the colder) and its poles 4 K colder, parked as known (the user, 2026-11-19, M91): its clouds at 40 to 60 degrees reflect more than CERES's over the oceans (0.40 where 0.35 at 40 to 50), the ice's brightness adding to it; its heat transport Earth's. No physical fix found: the measured cloud water (AMSR2) and the satellites' cloud thicknesses (MODIS, ISCCP-H) reflect 1.4 to 1.9 times CERES's through the model's optics, which meet the published radiative kernels, a gap the literature does not close; the model's clouds, half the measured water under CLOUD_THICKNESS's thinning, stand nearer CERES than either. Revisit with 5G's cloud types, or when a measurement closes the gap (research notes: "Cloud reflectance under a low sun", "Cloud water and drops by latitude").
- The equator's peak under the uniform transport; the vapour's latent heat carried with its warmth (Frierson et al. 2007; Roe et al. 2015), its own later milestone, every wet body's finish with it.
- The tropics' rain a third over Earth's and the storm tracks' four tenths under; a wide tropical continent's west coast arid.
- The trades at two thirds of Earth's stress, no equatorial easterlies, the westerlies at 42°: the air above the friction layer that feeds it its momentum (Stevens et al. 2002) and the heat engine's work (1.3 W/m² where 1.9 to 2.5); the sea's overturning waits on them, a third of Earth's water across 10°.
- TRAPPIST-1e under its own clouds still has dry land under the star and thin nightside ice cloud. Its nightside sea ice equilibrates under coupled wind drift and 2D SSA spreading (F446, M116). At the 5C gate the separate aquaplanet averaged 255.1 K with albedo 0.285 and 65% of the dayside open. It remains warmer than the THAI Hab 1 models.
- The sea glaciers' equations have no shear in them (F446, found in M134). Every row of the ice spreads along itself and every column along its own, and nothing but the water's faint drag keeps one from sliding past the next. On one of six made-up globes a strip along a meridian slides at 63 km a year in the equations' exact answer, where the ice about it makes 90 m (`out/m134/ssa_islands.py`). The solver hides that. It runs into both its limits, 240 steps and 20 passes, and ends 1 to 10% short, that strip at 92 m a year. TRAPPIST-1e spends some of its longest waits there. With the shear in, solving whole rows and columns at a time should take a tenth of the steps (`ssa_try.py`). It needs its own before and after.
- The polar night's clouds keep -0.9 W/m² from space where the Arctic Ocean's +14; the polar winter's downward infrared against the Arctic's; the polar ice unsettled under the own-clouds tier. The Earth-like's polar sea ice 5.1 m by the end of its winter, over the Arctic's 0.5 to 4.4, its check held under 5.5 m (M113): what grows it past the Arctic's, to find.
- The upper stratosphere some 35 K warm (carbon dioxide's line cores, to Phase 6G's column); the star's own spectrum and the clouds' bands (to Phase 6R's lights).
- The air's profile against the measured ones (F404): Earth's mean against ERA-Interim's annual global mean (the US Standard Atmosphere, a mid-latitude profile, some 6 K colder at 5 km) within 1 K to 700 hPa and 1 to 5 K warm from 600 to 250 (M93; 5 to 6 before); its warmest tenth's air 9 to 13 K warm over a ground 3.6 K warm (the equator's peak, above), its coldest tenth's 6 to 9 K cold below 600 hPa over its cold ground; at 100 hPa 9 K warm, the stratosphere's floor the cell's tropopause everywhere where ERA's stands at 192 K over the tropics and 220 over the poles (the stratosphere's own overturning); 14 to 63 K warm from 30 to 60 km. The clouds' sky reads the column's own air since M97 (F410; its gravest wave 45.9 m/s where 44 to 53), its tropopause at its skin where the air comes down to it, so that the lifted air's floor at the cell's cold point stays above its clouds' tops. Under the stated law the Earth-like's mid-latitudes' air at 700 hPa 1.6 to 1.9 K under ERA's, its clear sky over 60 to 70 degrees 10.8 W/m² under CERES's, its polar sea ice 4.6 m (M93). Venus's air from 40 to 55 km 16 to 51 K cold on its ground's adiabat, the stable layer its windows' radiative transport holds (Lebonnois et al. 2015); in its own radiative zone above, within 24 K of Pioneer Venus's probes from 60 to 80 km (M94; 36 to 54 K cold at its skin before). Titan's tropopause 12 K cold and some 15 km high, its stratosphere to 130 km 10 to 28 K warm. Mars's 22 to 31 K cold from 15 to 30 km (its dust, 5D) and some 50 to 85 K warm above 60 km. The Rayleigh coefficients by the inverse fourth power, 2.6 percent under Bodhaine's at 440 nm.
- Titan (rounded off at M113, the user, 2026-12-01; parked for 5C rather than chasing its uneven seasons further): its contrast from equator to poles some 0.7 K under its methane's cycle (F431 to F433), where 2 to 3 is measured; its rain north of 60 degrees 29.5 kg/m² a year, south of 60 27.7, where its GCMs' north takes some half as much again, its check held over its south's (M113); its lakes south of 50 degrees 18 percent of its land, where its liquid covers 0.3 percent of the area (Birch, Hayes and Perron 2025), north of 50 degrees its sea and lakes 22.9 percent of its area where 12 (F435, F436, M113); its tropopause some 5 K cold and its air from 80 to 100 km 22 to 25 K warm, its ethane and acetylene not in its column; methane's whole depth in its star's light growing as its mass, where strong lines grow as its root (F443); its year's checks reading its year without the ground's shape (19.4 kg/m² a year of rain).
- Pluto's air averages 1.19 Pa under its flowing nitrogen caps where its input is 1.0 (F447, M117). Its check is held within 20%, to restore 5%.
- Soft ice stands on the banks of a narrow, deep trough and sags in its middle, by up to some 150 m on Pluto at full size and more on previews (F474, seen in M129). Its check away from such troughs holds, and the rest stands as `KNOWN (M128)`. One level for each whole pool, once the flow has brought it its ice, is the mend to try.
- Frost of the air's own gas does not see on the finer maps that high ground has thinner air and freezes it later (F239, F486).
- Whether methane is liquid at all through a body's history still goes by 90.7 K, whatever nitrogen its air holds. Under Titan's it never freezes (F486, Engle et al. 2024). Mending it changes when Titan's rain began, and waits with its methane. The slopes, the soil, the ground and the caps have asked its own point since M132. A liquid also counts as boiled away by the body's warmest place, where its vapour would gather as liquid on the coldest (F488).
- Titan's rain had never come to its balance, in any milestone, and its climate ran under a first guess some thirty times too wet (F494). Its lakes held what its year gave them, however little liquid it has. All three are mended since M133 (F494, F495). In that drier climate it keeps 137 recognisable craters over 50 km, where 25 are known, and those that are measured are no more worn than its own. So something other than rain erases them (KNOWN, M133). What sand pushes out of its lakes stands nowhere. Since M135 half as much rain falls on it again, and its storms with it (the item on its rain below).
- The lakes of a world with a sea of water are not taken from that sea (F495). It matters where they hold much of its water, as on a drier Mars. It comes with every liquid's sea (Phase 9).
- Where a world's rain and its climate have not come to agree, its maps show rain that its climate did not run under. The sidecar says how much (`rain_out_of_place_fraction`): M133 mended what had kept some from agreeing: rain that piled up on a few places (F492, F493), and air too slow to come to its balance (F494). What is left is 10% on TRAPPIST-1e, 7% on Titan, 3% on the Earth-like and 1% on the full-size methane world.
- A past wet age stops before its climate and its rain agree (found in M134). They take turns until all but 3% of the rain falls where it fell before (F487), but a draft gives them three rounds. On the cold methane world's first such age, 3 billion years in, the rounds bring 0.4, 2.4, 3.1, 6.0, 6.2, 3.7 and 4.9 kg/m² a year, and only the last is settled. Its rivers therefore run under 6 where 5 is right, and ran under 2 in M133. Water's past ages run one year only, under a first guess of their rain: 35% of the Earth-like's falls elsewhere than what its climate ran under, and 45% of TRAPPIST-1e's. The log says how far off each is (`loop's year`). Begin each age from the last one's rain in place of a dry year, and the finish from the loop's last. That should settle them in a round or two, and save the Earth-like two or three of its eight climate years.
- The climate's temperatures stand at the sea's level, however little of the body that sea covers (F237), though the heat it balances is that of the ground the light falls on. Titan's plains stand 690 m over the trough where all of its liquid would lie, and so half a kelvin under its climate's mean. The mean height of the surface, the sea at its level and the land at its own, would be right on any body. It would warm every world with high land, so it needs its own before and after (M133).
- At a coast under a star that never moves, the rain changes two- to threefold from one of the climate's cells to the next, one and a half times until M133, and the cells' corners show in TRAPPIST-1e's rain map. The air rises cell by cell there (F379), and the rain is read smoothly between them (F273).
- Early-wet Mars's rivers stand at a tipping point. Set 0.05% nearer its star, its highlands from 60 to 80 S lose over a kilometre that they otherwise keep (M131). Look at how soon a valley that reaches a highland takes all of it.
- The air over wet land is held as moist as its whole column. Ground wet with a liquid that evaporates freely then stands under its air by the air's dew point, some 6 K on an ammonia world (F487).
- Snow counts as runoff even where nothing ever thaws, so a cell that no ice covers in deep cold can hold an open pond (two stood in holes of TRAPPIST-1e's ice until M130 closed those). The rain that wears craters already asks for a thaw (F471). The rivers of the whole history should too.
- The Earth-like has too few closed basins: 16.7% of its land drains to no sea at full size and 9.8% at the tests' (KNOWN, M132), where a fifth of Earth's does. The user accepts that as within error (2026-12-30). **If inland basins or lakes give trouble again, look here first:** (1) what closes a basin. In real deserts wind hollows and dunes do, and in the model the wind works after the rivers. (2) The ground's small bumps, for false ones had closed 2% more in its deserts until M132 (F54). (3) How the finish fills and cuts through what stands between a hollow and the sea (F277, F445), for the share differs from the tests' cells to full size. (4) The year's own balance, which decides whether a basin's lake spills (F434, F436). `closed_land_fraction` in the sidecar gives the share.
- Rivers can leave speckles where runoff reaches zero. Rain still omits airflow turning around a range and waves in that flow. Absolute incision depth depends on grid spacing and time step (F277, F450).

**Tried, not kept:**
- An overturning's stability as a share of its vapour's energy alone (M133, F493): as good over methane, but in cold air it draws in nearly as much vapour as in the tropics, and it dried out the whole south of Early-wet Mars.
- What an overturning no longer carries between two places since F492 given to the eddies, which mix vapour where it gathers it (M133): the Earth-like's wettest latitude comes right, 6.2 mm a day for a measured 6.1, but 10 to 20 degrees rain 4.1 for 2.6 to 3.0 and their clouds fail a check.
- Regional caps (F281): Pluto's methane hemmed in.
- A last lid's surface renewal alone (F294), before the regional lid.
- A boundary layer between the sea and its free air (M72): the model's one air at a place is what its sea touches, its clouds' inversion is measured against and its column hangs from; a layer between them wants its own node and budget (patch in research/patches).
- The surface wind's momentum from the air above its friction layer (M80): the model has no free troposphere to give that air its wind (patch in research/patches).
- The finish's years started from the end of the one before and held to 16 years (M86): TRAPPIST-1e's eye 7° wider on its west, its edge in steps; a settling that leaves aside ice that only thickens changed nothing.
- The patchiness of a cloud by the sun's height in place of one equivalent depth (2026-11-19, offline): 1 to 2 percent of its light, where the clouds' excess at 40 to 60° is 20 to 25.
- The clouds' water anchored on the microwave measurements with the measured patchiness (2026-11-19, offline): 1.5 to 1.9 times CERES's light, the more in the tropics; the measured spread of thickness moves it by 10 to 25 percent.

**Gate:** Dry belts and rain shadows on the Earth-like, lobate inland ice margins and calving at open coasts on the continental locked world, valley networks on early-wet Mars's old terrain, and Titan's polar seas.

At the close, 2 of 40 calving cells touched connected open ocean on the continental locked world. The other 38 bordered isolated pools. Titan passed the combined liquid check through its polar lakes. Its common-level sea alone lacks that polar concentration. The 1 December calibration deferral stands.

#### 5D: Dust, sand and chemistry

**State:** Under way since 2026-12-21. [M121](docs/phase-reports/phase-5.md#the-hundred-and-twenty-first-milestone-seasonal-winds-and-grain-thresholds) measures the wind needed to start grains (F451). [M122](docs/phase-reports/phase-5.md#the-hundred-and-twenty-second-milestone-available-dust-and-sand) accounts for grain supply and cover (F452). [M123](docs/phase-reports/phase-5.md#the-hundred-and-twenty-third-milestone-wind-over-terrain) lets the ground speed, slow and shelter the wind, and carries sand and dust over test terrain (F453 to F456). [M124](docs/phase-reports/phase-5.md#the-hundred-and-twenty-fourth-milestone-the-wind-on-finished-worlds) runs it on Mars, Titan, the Earth-like and a world in between, and leaves the airless Moon alone (F457 to F461). [M125](docs/phase-reports/phase-5.md#the-hundred-and-twenty-fifth-milestone-titans-sand-and-the-winds-near-the-equator) makes Titan's sand from its haze, gives rainy worlds their storms, and lets sand fill lakes and spread into seas (F463 to F470). [M126](docs/phase-reports/phase-5.md#the-hundred-and-twenty-sixth-milestone-a-faster-wind) halves the time its wind takes. [M127](docs/phase-reports/phase-5.md#the-hundred-and-twenty-seventh-milestone-rain-and-sediment-wear-the-craters-down) wears craters by the rain on them and buries them in sediment (F471, F472), and lets a volcano's lava fill what rivers cut from it (F473). [M128](docs/phase-reports/phase-5.md#the-hundred-and-twenty-eighth-milestone-ice-that-finds-its-level) lets nitrogen and carbon dioxide ice find their level (F474), wears every landform by the rain since it formed (F475), and sends what glaciers grind off on with the water (F476). [M129](docs/phase-reports/phase-5.md#the-hundred-and-twenty-ninth-milestone-one-model-of-impacts-for-any-host) strikes every world by one model that holds for any host (F478 to F482), and gives its craters the depths measured on rock and ice alike (F483). [M130](docs/phase-reports/phase-5.md#the-hundred-and-thirtieth-milestone-ice-over-low-ground) closes false seas under ice sheets and lets the ice lie level over ground below the sea's old level (F485). [M131](docs/phase-reports/phase-5.md#the-hundred-and-thirty-first-milestone-snow-by-its-heat) melts the finer maps' snow by the heat that reaches it, lets any volatile snow, and mends evaporation on every wet world (F486, F487). [M132](docs/phase-reports/phase-5.md#the-hundred-and-thirty-second-milestone-craters-in-a-thin-sea) gives a world of mixed liquids one sea in its history and on its map, thaws the ground at its own liquid's melting point, and lets rain wear what stands out of a shallow sea (F488 to F491). [M133](docs/phase-reports/phase-5.md#the-hundred-and-thirty-third-milestone-rain-that-spreads) spreads the rain on every wet world, for how much vapour rising air draws in now holds in any air (F492, F493). Slow airs like Titan's come to their balance, and a body's lakes and sea hold the liquid it has (F494, F495). [M134](docs/phase-reports/phase-5.md#the-hundred-and-thirty-fourth-milestone-a-wind-found-again-in-part) lets the year's winds meet again only the ground that has changed (F497), and the wind blow over the poles (F496). [M135](docs/phase-reports/phase-5.md#the-hundred-and-thirty-fifth-milestone-ice-shells-that-take-their-own-shape) lets each ice shell find its own thickness from place to place, where it breaks, and how high it floats by the density of its ice (F498 to F505).

**Builds:**
- Aeolian transport: wind stress against the threshold friction speed (Iversen and White 1982); dust stripped where the stress passes it and laid where it does not; wind streaks behind craters; dune fields where sand gathers in basins and crater floors. Done: F451 to F466, F469, F470. Its colours follow with the weathering.
- Sand made by weathering and sorted in transport by grain size and density. Sorted by size: F456, F460. Titan's organic sand from its haze: F467, F468. Sand from rivers and weathering to come.
- Chemical weathering, each material only where its process makes it: oxidation to red dust, hematite and nanophase oxides (Mars); basaltic sand kept dark where the dunes keep it fresh; soils; quartz sand from a granitic crust worn by water; evaporites where a closed basin's water evaporates faster than it is fed (chlorides and sulfates on Mars, salt flats on an Earth-like); olivine where weathering is weak and sorting gathers it; tholins from methane photolysis, the haze settling over the whole body and showing where no frost buries it, the frost-free belt the volatile cycle leaves (Pluto's within some 10 to 20° of its equator, F258), their low albedo (Cthulhu's bolometric Bond albedo 0.12, Hofgartner et al. 2023) fed back into the energy balance so that dark ground keeps itself free of frost, the belt's edges set through the obliquity's cycle (Cthulhu's haze ends at the permanent diurnal zone's 13° north, Stern et al. 2020); Venus's rocks altered by its hot atmosphere; a melt's gases by its mantle's redox and the carbonate stores (from 5B).
- Sublimation and periglacial textures.
- The frost's ageing (from 5B, F257): the dust a seasonal frost gathers from the air as it lies and its grains' growth into translucent slab, so that a frost laid in a dusty season is the darker (Mars's northern seasonal cap some ten times the dustier, Gary-Bicas et al. 2020) and a slab shows the ground under it (the south's cryptic region, Kieffer et al. 2000, though Mars Express found no clear ice there, [Langevin et al. 2006](https://doi.org/10.1038/nature05012)); the measured spring albedo stands for both meanwhile. Until then every ice hides the ground by its mass alone, as fine frost does (F239), a perennial film too. Pluto's methane has grains of 0.07 to 1 mm ([Protopapa et al. 2017](https://pages.astro.umd.edu/~dphamil/research/reprints/ProGruReu17.pdf)), so a film a few millimetres deep would hide the ground or show it by its grain.
- Atmospheric filtering of small craters.
- Rays by composition (audit T4); the colours of Mars, Titan, the tholins and Miranda (audit M11).

**Open:**
- The two published sets of thresholds on Mars disagree by a factor of 2.2 (F457).
- The wind keeps its direction over any terrain (F453). No dust devils, attrition or slip faces (F461).
- A million years of the present year's wind. The climate's own cycles do not move the grains, and Mars's dunes hold several times more sand than they gather in that time (F461).
- The ground gets its colours before the finish's rivers, waves and glaciers work it (M130). A delta or a floor the sea has left keeps the colour of what lay there before.
- The cube shows in the wind's deposits, since M124. On a level world with winds alike at every longitude a sand sea comes out 12% deeper toward the edges of the cube's faces than at their middles, on grids of any size. In ground the wind has nearly emptied, the film left there steps by two to three times across an edge, as Mars's thinnest dust does at 45° E. It must go before dust colours the ground.
- 96% of Venus's dust lies within 1.5° of its equator since M124, where its steady winds meet and die away, up to 225 m deep in single hollows. Winds by day and down slopes, which would stir it, are left out, and only sand fills a hollow (F469).
- Over half of Mars's dust lies in one belt just north of its equator, where the year's winds meet. Its seasons turn about its orbit some twenty times in the million years the wind blows, and would carry the belt from one side of the equator to the other. This wants the climate's cycles above.
- Titan's lakes are right when one pole clearly leads, whichever it is, and there is the right amount in all (the user, 2026-12-29). Its preset holds the 0.84 m its lakes and seas are measured to hold ([Birch et al. 2025](https://arxiv.org/abs/2502.02556), after Hayes 2016; the user's choice, 2026-12-26). Since M133 both hold with nothing fitted for them (F495). On its map they cover 20.7% of the ground beyond 50° N and 0.1% beyond 50° S, for a measured 12 and 0.3, and hold 0.55 m of the 0.84, for sand has filled some. Its polar ground is too level, so its lakes are too wide and too thin. Its shell's shape by its tides comes out level (M135). Until M133 its lakes hung on how wet its year began, and their split changed with every version.
- How many of Titan's craters stay recognisable hangs on how much rain its history brings. By a line at 15% of their fresh relief it was 8 over 50 km in M129, 70 in M131, which cooled Titan by 0.2 K and did not say so, and 57 in M132, where the real one has 25. In M129 most of the old ones kept 4 to 10% and the young ones 29%, where five of the six real ones over 30 km that have been measured keep 40 to 90% (Neish et al. 2013). The count waits with its methane.
- Titan's dunes lie in two belts right round it, over 7 m deep on 10.2% of the body (M129), where the real ones cover 17.5%. The rest of its sand fills ring troughs, old hollows and the shallows of its sea. The belts are straight and even, where the real dunes are broken and lie in broad lowlands up to 400 m deep (the user, 2026-12-26; Le Gall et al. 2012). Its shell has broad highs and lows since M135 (F505), and the belts run straight across them, for such ground is too gentle to turn the wind. What is missing is a wind that differs from one longitude to the next.
- A large icy moon had no broad highs and lows until its shell's density came to differ (F505, M135). The methane world's sea now covers 30% of it, in basins. Before, half of the methane world's southern ground lies within 0.6 m of one level, so that a sea 20 m deep in the mean covers 93% of it (M132). On a full map swells 30 km wide and 15 m high stand among the sea's shallows and make its coast an archipelago, which the user finds right. A preview is too coarse for them and shows a smooth coast, so such worlds are judged at full size. The history's sea lies over ground that does not show the small craters, and covers what the finish shows as islands (F490).
- Of the seven liquids the model knows, only water and methane had been tried on whole worlds before M131, and ammonia since. The user asked in M132 whether its mends hold for all, so three more were made up (`out/m132/liquids`). Sulfur dioxide's sea comes through, with 23% of its rain still out of place. A sea of nitrogen under nitrogen air freezes into caps 21 km thick at the poles, for the traps do not know a sea that is the air's own gas. Its vapour should keep the poles at the sea's own temperature. A carbon dioxide sea under 20 bar at 240 K does not come through its climate in 45 minutes, for a reason not looked for.
- A trace of sulfur dioxide warms too much: a thousandth of it in 0.6 bar of nitrogen heats a world at 1.7 AU by 287 K. Its clouds are scaled from Venus's.
- A preview shows less of an old icy shell than a full map does. Titan's lid has held up swells some 30 km wide and 16 m high since it formed. They are as wide as two cells of the history's grid at full size and too narrow for a preview's, whose plains are level to 0.2 m (M132).
- What opens Miranda's rifts (M135). In the model all of them, up to 9.4 km deep, had opened as its ocean froze again 0.7 to 0.9 billion years ago. That freezing now fills the room the melting left (F501), for a moon that melts and freezes ends as large as it began. The real rifts are deeper still (Verona Rupes). To look at: the pull of the coronae's upwelling, for Arden Corona's scarps look like tilted blocks over one (Pappalardo et al. 1997); the tide's own cracks while its resonance held, for cracks are only made for an ocean of today; and the vapour that gathers under the ice, which the authors of F501's law take for the coronae's cause.
- Enceladus's thin zone is narrower than the real one (M135). Its young ground ends some 25° from the middle, the real one's some 35° from the pole, and its past terrains take the same size, so that less of it is renewed. The slots warm the ice over 70 km about them (F502), a stated choice. Nothing turns the body so that the thin place comes to its pole, and the past terrains still come by F53's stated period, though the shell's own history has one break that stays open. The two belong together: a body that turns leaves its old terrains behind it.
- Titan's poles both lie some 350 m under its equator, 363 m in the north and 317 in the south over its geoid (Corlies et al. 2017), and no law here has them (M135). By F500 uneven heat cannot, for the ice's flow and the ocean even it out. Ethane that rains at the cold poles, soaks in and makes the crust denser may (Choukroun and Sotin 2012). Its seas would then gather more surely, and at both poles alike.
- It rains 0.67 kg/m² a year on Titan, half of what fell before its seas lay in deep basins (M135), where climate models have 5 to 45. Its storms therefore move a seventh of the sand that a climate model's do, a fifth on the tests' cells (a third until then), and the rims of its widest old craters keep 41% of their height there, 35 until then and 5 in M127 (both `KNOWN (M135)`). And its lakes hold 0.92 m on the finest map where the year's hold the 0.84 it has.
- The coasts of Titan's seas are smooth, where drowned valleys cut up the real ones (seen from above, M135). Its rivers have filled the ground round them level with the liquid, so there is no valley for it to drown. The large sea's straight sides are its basin's own: a round basin keeps a round sea, and the density's ground has them before any river (`out/m135/lattice135.py`, `basin135.py`).
- On the sea floor the sediment of neighbouring rivers meets along straight seams, 30 to 60 m high, and ends toward the deep in straight fronts (seen on the cold methane world's first real seas, M135). Each mouth fills the cells that lie nearest to it up to its own height. Currents would spread it across. The Earth-like's round deltas have the same root: a mouth that never moves.
- Enceladus's plume lays down some four times the ice that it is seen to bring up (F503, from F47). It decides how white and how muted the moon is, so lowering it needs its own before and after.
- Under rain (F471) no lake shelters a crater's floor, no river breaks in through its rim, and arid land wears its craters more slowly than temperate land does. On Earth the two wear alike.
- How much the loop's rivers cut depends on the size of its cells (F445).
- The great impacts that came before a crust could keep craters leave nothing (F482, M129). Mars's lowlands may be of that age, and by the asteroid belt's own sizes only one Mars in forty gets such an impact later. A crust's thickness would remember what its relief forgot.
- Old ground keeps too many craters (M129, against papers the user got on 2026-12-28). The real counts on Ceres, the Moon and Mercury are what the model makes after 3.7, 4.3 and 4.2 billion years ago, the same date for small craters and large ([Hiesinger et al. 2016](https://doi.org/10.1126/science.aaf4759); [Fassett et al. 2012](https://doi.org/10.1029/2012JE004154)). Real ground holds 4 to 7% of the craters it would if packed full. The model's holds 8 to 16% of those it stamps one by one, and the smaller ones a rule keeps to 5%. First what the three share: when a crust begins to keep its craters, today one number from the Moon scaled by the root of the radius (F482, section 4.15 has the law to come), how hard it is struck at first (F479), and how often and how fast bodies meet inside a belt (F480). Only if Mercury still stands out then, its early lava, which renewed all of it until 4.0 to 4.1 billion years ago ([Marchi et al. 2013](https://doi.org/10.1038/nature12280)). That is no knob to turn (the user, 2026-12-28): Mercury erupts by the same process as the Moon and Mars, from the mantle model they share with Venus, all set together (F121 to F125), and it would take several times the lava it has. What must be found is why Mercury should have more. A mend must be a law for any host and never a fit to one world.
- The Earth-like's rivers lay round, separate deltas along some coasts, larger since they grew longer (M127). They look odd (the user, 2026-11-21 and 2026-12-26).
- How long a haze has fallen is an input for each gas (F467): the body's age, or on Titan 0.5 Gyr by its methane's isotopes. It should follow from a budget through time, what the interior gives up of the gas against what light destroys, for every gas that makes a haze. The time Titan's shell began to churn, which may have let its methane out, cannot stand in for it: over the likely stiffness of its ice it falls anywhere from 4.5 Gyr ago to never. The rivers' history does not read this input. Methane rains on Titan for 1.5 Gyr, from when its ground first passes the melting point. In a trial with rain for the last 0.5 Gyr alone (M127), 164 of its craters over 50 km stayed recognisable, where 10 do now and the real one has 25. Liquid then covered 24% of the ground north of 50° N and 20% south of 50° S.
- An ice sheet's edge on land is smoother than real ones (the user, 2026-12-27). On the Earth-like it lies further out where the ground is higher, the summers cooler and the snow heavier, over some 500 km, and those hardly differ over 100. M127's edge was more ragged, but by chance: its bays followed none of the three. Real ice sheets spread in lobes and streams where they slide over soft, wet ground and down troughs ([Clark 1994](https://doi.org/10.1006/qres.1994.1002); [Margold, Stokes and Clark 2015](https://doi.org/10.1016/j.earscirev.2015.01.011)). The ice here slides by its warmth alone, whatever lies under it. The loose cover is known at every place, so the ice could slide faster over it.
- A glacier that ends on land leaves no moraine, for one is narrower than the cells, and its whole load goes to the rivers (F476). Its cut follows one glacier's law, the speed squared (Herman et al. 2015). For ice sheets the speed to the power 0.65 is advised (Cook et al. 2020).
- On some worlds the wind step still ends before all the sand has come to rest. On that trial Titan 0.06% of it could still lie elsewhere, 59 times the limit the tests hold the presets to (F461).
- The wind step and the climate still take most of a windy world's time. A world whose sand hardly changes its ground meets each wind once, so that M134 saved it nothing there (F497): the Earth-like, TRAPPIST-1e and Mars. More than half of a year of wind goes into what each of its hundred winds does to each sand in each cell. The Earth-like's climate runs eight years, four for the rivers of its past and four again for the map (5C's open items). The wind's solver holds up to 8.4 GB at full size in its first step.
- The canyons that a volcanic rise tears open look like slots cut with one tool, with parallel walls and round ends (F105; found in M134). On Early-wet Mars one is 2,100 km long, 200 wide and 6.6 deep at 16° N, 29° W. Valles Marineris widens and narrows, its walls are cut by gullies and landslides, and its ends split into narrow faults. Which places tear hangs on little: with the wet age's rain moved by 2% (M134) there are 14 canyons where there had been 12, some of them elsewhere.
- An ice that is a trace in the air, as water is on Mars and methane on Pluto, begins in its coldest places and trades with the air by metres to some tens of metres in the million years the flow runs for (F474), where its caps are a kilometre thick and more. So where it lies is mostly where it begins.
- On Pluto methane gathers some millimetres deep in a million years, and the maps draw that film as bright ice: on patches of a belt at 25 to 35° S in M128, and on low ground down to 7° N since M129. Between 7 and 12° N high ground has none, which leaves square-cut notches in the bright cap's edge (the user, 2026-12-28), level because the climate is the same at every longitude. Haze settles there as fast, some 3.5 m in a billion years by a very uncertain estimate (Grundy et al. 2018, Icarus 314, 232), and would darken it. It comes with the haze settling on the ground, above.
- Pluto's methane frost near its equator lies on the wrong ground. The model's air holds as much methane at every height, so the frost takes the low, dense air. The real one's lies on mountain tops and crater rims, for methane gathers in the air some kilometres up ([Bertrand et al. 2020](https://doi.org/10.1038/s41467-020-18845-3)). It wants a trace gas's own profile in the air.

**Tried, not kept:**
- Holding the evaporation's law (F305) where it turns round (M128). Where the air is much warmer than wet ground, by 28 K at 76% humidity and by 7 at 30%, the law gives the more vapour the warmer the air, though warm air lays its water down on cold ground. A year of the small Earth-like passes that point twenty million times, nearly all on dry ground, and came out the same to a thousandth of a kelvin with the law held there.
- Finding the wind again over the ground its sand has reshaped only once 5% of the sand is concerned (M126). Titan's sand came out twice as far from what finding it at every step gives.
- Fewer steps for the sand's solver (M134). Six steps make up its million years. Against thirteen, six leave 1.9% of the Earth-like's finer sand and 3.8% of its coarser sand elsewhere, four 2.8 and 5.5%, and three 4.0 and 6.9%, for 30 and 50% less of the solver's time.
- Starting the search for where grains rest from the last step's answer (M126). Thin films of sand came out worse, and with them a tenth of the Earth-like's dust.
- Slowing a glacier by the ice it must still pass as its trough deepens, in place of a limit on the trough (M128). More rounds dug deeper all the same, to 12 km.
- Finding the rivers and lakes again over the sand the wind has laid (M127). More rain falls on Titan's poles than dries off, so its lakes filled every hollow the sand had left there and flooded three quarters of the ground north of 50° N. In M133, with its liquid held to what it has, they spread in films a few metres deep over a seventh of its southern ground, where such a film would sink into the sand.

**Gate:** Mars's dust albedo correlates with its topography and wind as on Mars, its colours measured; Titan's dark equatorial dunes.

#### 5E: Surface physics on every body

**State:** Planned.

The resolved-scale processes that give a surface its natural variation, on every body with or without an atmosphere, each a stage with its own fields, run at the finishing resolution, none of it left to a texturing pass (see "Variation within units" in 4.12 and Phase 7). It opens with the first shell (section 4.15; the user, 2026-11-19), so that its processes on icy bodies run on the crust the first shell gives: four steps, each checked before the next, the icy presets' renders kept before the third and the fourth to compare.

**Builds:**
- The melt at a body's birth, derived and read by nothing yet: each material's melt fraction from the heat the body took against its melting points, and how far its rock settled; checked against the measured differentiation of the moons and dwarf planets before any stage reads it. Research first: the heat by when and how fast a body formed (its short-lived radionuclides), an input ExoGen does not yet hold, derived or anchored on a measured case such as Callisto's.
- Dust from outside (F126's open item): the impactor dust an airless surface gathers through its age, darkening it by its age and gathered by its lag, on every airless body. Before the first shell, since a Ganymede whose first shell froze from a clean ocean takes its dark terrain from this dust and its lag, not from its accreted mixture.
- The icy first shell: an icy body's crust from the melt at its birth (section 4.15), the shell's dirt by how far its rock settled, its ocean's freezing cracking it and driving liquid out; in place of today's crust as it accreted over a fully sorted interior, and of the rule that renewed ice is clean (F126).
- The first shell's density by place (the user, 2026-12-29; section 4.15): how much rock its ice holds from one region to the next, from its causes and not as one mean, so that large icy worlds get broad highs and lows. After the first shell, which it stands on. Research first: the causes, and the heights measured on Titan and other icy bodies over hundreds to thousands of kilometres.
- Gardening of thin ejecta into the substrate; small craters degraded and infilled by later impacts.
- Regolith creep and talus on slopes.
- Frost segregated by slope (begun in Phase 4 for ice); sublimation pitting and knobby degradation of dirty ice.
- The obliquity's swing in the ices' gathering, with the lag a sublimating ice leaves (from 5B, F259): the swing measured, Mars's between 15 and 35° in some 120 kyr (Laskar et al. 2004), Earth's between 22.1 and 24.5° in 41 kyr, Pluto's between 104 and 127° in 2.8 Myr (Bertrand et al. 2018), Ceres's between 2 and 20° in 24.5 kyr (Ermakov et al. 2017); its high epochs make Mars's summer pole its warmest place and, without the lag, gather its water at the mid-latitudes, where a polar deposit keeps through them under its lag (Levrard et al. 2007). With the lag Mars's southern layered deposits keep against the north's better trap.
- The ice's sublimation through its days and seasons, net of what its vapour lays again about it and of the gardening that mixes its lag in (from 5B, F256): the lag reads the year's mean temperature, since its gross sublimation through the day, some 10^4 to 10^5 times the mean temperature's on Callisto, would lay a lag over clean and young ice alike.
- Dust and frost deposition that follows topography and wind.
- The caps' exchange with the air at their own heights in the year (from 5B, the user, 2026-11-02): the frost's own gas's caps (F258) stand at the frost point of the datum's air, where their surface's is lower by its height's thinning of the air, some 0.03 K a kilometre for Pluto's nitrogen and 0.7 for Mars's carbon dioxide.
- The fidelity items moved here from Phase 4F: dark palimpsests (M2), the coronae's dark belts (M3b), Europa's bright old bands (M5), Callisto's degraded troughs (M13), a subsided Valles Marineris (M32), Io's layered plains (M37), Pluto's oldest faults worn down or buried (F233), Mars's central pits in ground ice (S9), Venus's climate drive (M26).

**Gate:** on crops of Mars, Titan and Pluto, the terms of Phase 4F's gate for every new process (no analytic outline, no one-cell contact, no single-scale repetition), and no regression on the Moon, Io and Enceladus. The first shell: the measured differentiation of the moons and dwarf planets by their moments of inertia (Ganymede fully sorted, Callisto and Titan in part); Ganymede's dark terrain and lanes at their measured albedos (0.29 and about 0.5) and Callisto as dark as it stands, now from the first shell and the dust; the icy presets' gates of Phases 4 and 4F held again. The shell's uneven density: the spread of Titan's heights by scale against its measured ones (Corlies et al. 2017), where today's tropics are level to some 10 m, and that of every other icy body whose heights are measured, by one law with nothing fitted to a body.

#### 5F: Io, Thaumasia and molten surfaces

**State:** Planned.

**Builds:**
- Io's activity on the general pipeline (from Phase 4F, audit S3, whose survey lists what the Io regime switches): paterae, plumes, flows and mountains by the heat-pipe share, laid on a surface that accumulates its history and that burial renews, Io the limit; the mantle with its heat pipe; the sulfur and SO2 from the volatile inventory and the plasma's alteration from the parent's magnetosphere; with Io's water lost beside Mars's (5B), so that bodies between the Moon and Io and between Io and Europa come in by degrees.
- Io's frost to its coldest ground (from 5B, the user, 2026-11-02; audit M7): the frost's temperature through the day since F256; the gas its frost sublimes condensing on the coldest ground its atmosphere reaches, so that bright frost at the equator traps it before the mid-latitudes, with Io's surface on the general pipeline.
- A plateau's spreading on a weak layer and the belt it piles at its toe (from Phase 4F, audit M42): Mars's Thaumasia highlands as the toe of the Thaumasia plateau sliding on the salt and ice its early water left (Montgomery et al. 2009), and Phlegra Montes if its origin allows.
- Molten surfaces (the user, 2026-11-10; section 4.15): the emissive map, Io's lava lakes and fresh flows first; molten rock as a kind of liquid with a melt fraction; the relief relaxing by the melt's viscosity; the rock-vapour atmosphere by the frost-held atmospheres' law, its mineral snow laid on the cold side; a magma world by starlight (K2-141b's inputs) and by tides (an Io pushed harder).

**Gate:** Io's look at the standard of Phase 4F's gate; sweeps from the Moon to Io and from Io to Europa with surfaces between theirs; a belt at the Thaumasia plateau's toe; a sweep from Io to a magma world by tides, and along the starlit path LHS 3844b's dayside solid, GJ 367b's molten without an air and K2-141b's a pool under a thin vapour, each within its measured dayside and nightside; a pool's relief erased by degrees and a solid nightside that keeps its craters; K2-141b's pool and vapour within its published models'.

#### 5G: Weather and clouds

**State:** Planned.

Nothing on the surface reads it, so it comes last.

**Builds:**
- Weather model: two-layer moist shallow water on the coarse cubesphere with topography and zonal or day-night forcing, validated on the standard shallow-water test cases (Williamson et al. 1992).
- The superrotation of a locked world's air shifting its warm side east of its star and stretching its open sea along its equator, as climate models with dynamic oceans show it (Hu and Yang 2014).
- The jets aloft and the atmosphere's thermal tides (from 5C and 5A).
- Cloud type classification, structured primitives for tropical cyclones, hoods, plumes and dust storms, per-class export (section 4.7).
- The haze carried by the circulation (the user, 2026-11-19): a photochemical haze made where its star's ultraviolet reaches its parent gas and carried by the weather model's flow, its hemispheres, its seasons' lag and its winter pole's hood in the sidecar's table (section 4.7); its production by a law in place of today's stated index.
- Weather for renderers that run their own (the user, 2026-11-19): beside the final cloud maps, which serve a renderer that turns one map with its body, the climatology an engine needs to raise its own evolving weather on the climate's placement: the clouds by kind through the year, their cover and their base and top heights; the wind at their levels; the storm tracks' strength; the tropical cyclones' genesis potential; monthly on the climate's grid. With them the engine places cyclones and fronts where storms grow and carries them on the clouds' wind, holds low cloud back at ranges by the air's stability and the terrain, and changes the cloud field with the seasons; half its look artistic, its placement the physics' (principle 16), its long-run mean the exported climatology's, the target a renderer's guide states. The clouds' cover and heights by kind through the year the climate computes already and may go out before the weather model; until its own eddy statistics replace them, the wind aloft from the column's temperatures by thermal wind, the storm tracks from the Eady growth rate of that shear over the column's stability, the cyclones' genesis from the sea's warmth, the air's humidity, its spin and its shear.

**Gate:** Earth-like cloud fraction and its zonal profile match the climatology within tolerance; the Mars preset shows a winter polar hood and afternoon orographic clouds over the large shields; the locked ocean world shows a substellar cloud shield that shifts east as the rotation period shortens.

### Phase 6: mobile-lid plate tectonics (XL)

**State:** Planned.

**Builds:**
- Kinematic plates, boundary classification, subduction, collision, rifting, transforms, hotspots, re-organisation events.
- A lid that moves with the mantle's flow where its drag breaks it, making crust where it stretches and losing it where it converges (from Phase 4F, audit M42): Venus's mountain belts round Lakshmi Planum, from convergence over a downwelling between its overturns.
- Seafloor age-depth, passive margins and shelves, trenches, arcs, orogen ages.
- Integration with erosion so old and young belts differ.
- The rocky first crust (the user, 2026-11-10 and 2026-11-19; section 4.15): the melt at the body's birth by 5E's law, on 5F's molten rock, crystallising into a flotation crust on a small dry body and none on a large or wet one, its mean thickness and type in place of section 4.1's stated mean; the low-degree pattern stays stated or a giant impact's. Built apart from the icy first shell, the rocky presets' renders kept before it to compare; every rocky body's starting point moves, so its earlier gates are held again.
- The heat-producing elements (the user, 2026-11-20; section 4.15): one incompatible tracer from the first crust's last liquid through partial melting and the plates' crust, its heat in the heat flow by place, in place of the stated magmatic provinces (F171).

**Gate:** hypsometry is bimodal with peaks near +0.5 km and -4.5 km; mountain belts sit on convergent boundaries; shelves exist on passive margins; seamount chains align with plate motion; the Moon keeps its anorthositic highlands and an Earth-like has no flotation crust, from the law 5E's icy bodies already meet; the heat-producing elements' contrasts within the measured maps of the Moon, Mars and Mercury, their low-degree pattern stated; the rocky bodies' gates of Phases 2, 3 and 4F held again on their new first crust.

**Presets:** Earth-like with convincing continents.

### Phase 6N: the noise pass (M)

**State:** Planned.

Principle 16's noise, applied once to every body (the user, 2026-10-30): after Phase 6, when each body's look from its processes is final, so that it neither stands in for nor gets in the way of the processes before it, Mars's dust transport among them. It works at the simulation's scales, the global look included; Phase 7 carries the result below the grid to export resolution. Phases 6R and 6G run apart from the surface pipeline; their bodies join the pass if they are done by then.

**Builds:**
- Noise modulated by the physical fields the processes leave (a unit's age, a deposit's or a flow field's density, the crust's composition, the heat flux), its amplitude, spectrum and pattern from them, so that it follows each world's history and reads differently on every body.
- The regional shades across units (the lunar highlands' tones, Io's grey-green regions), features merging into fields, the texture inside units.
- Outlines warped and blobby shapes broken up by domain warping conditioned on the units, in the manner of SpaceEngine's volcanoActivity (the user, 2026-10-16: the way to Io's detailed albedo shapes): one displacement for every map, no farther than each contact's own transition width.
- The shores of lakes and seas, which are too even since false bumps left the ground beside them (the user, 2026-12-29, of TRAPPIST-1e's large lakes). Drowned valleys and the rock's old grain make real ones ragged. At 39 km a pixel the Caspian's and the Black Sea's shores are 1.35 and 1.36 times as long as a circle's about the same area and Lake Superior's 1.45. The two lakes, several times as large, have 1.36 and 1.32, and long arcs with nothing on them (F54, M132).
- The edge of the snow and frost on level ground whose climate is the same at every longitude. It runs along one latitude, and fades over some three degrees of it (the cold methane world's, 65° S). Real ones wander with the storms that laid them (M134).
- The rings' fine structure (from 6R).
- One calibration on every body together, against imagery of the reference bodies, once their looks from their processes are final.

**Gate:** each reference preset's global and regional look against its imagery, with the pass off and on. The pass realises and does not relocate: one warp moves every map together (albedo, height, units, materials), so that the maps stay consistent with one another; no point moves farther than its contact's own transition width (principle 13), so that each feature keeps the place its process gave it; each unit's area and each material's share stay within a stated tolerance of the pass-off maps, and no unit or material appears where neither side of a contact has it. Its pattern differs between bodies whose fields differ, and every noise field names the physical field that modulates it.

### Phase 6R: figures, rings and lights (L)

**State:** Planned.

Added 2026-11-10 (the user). Independent of the surface pipeline; its first item is small and may be taken in any gap.

**Builds:**
- The roundness check (section 4.14): whether a body rounded itself, from its thermal history and material, in place of the 400 km warning.
- The equilibrium figure: three semi-axes from spin, tide and interior, in the sidecar, the maps drawn on it and the ellipsoid datum made real (today the export treats it as the mean radius). Then the stages reading it, by degrees: gravity over the figure, sunlight on its true normals, the cells' areas.
- A list of moons in the inputs (mass and orbit of each), where one satellite stands today.
- Rings (section 4.17): the radial law, the moons' gaps, edges and waves, the strip's maps and the sidecar's radii; the ring's shadow in the planet's sunlight as an option. Its fine structure joins the noise pass (Phase 6N).
- The lights (section 4.18): the sunlight a sum over its sources, two suns and a giant's eclipses and light on its moon; every law run at no sunlight, the rogue planet. Each source's light in bands from its own spectrum (model stars' spectra in place of the black body), read by the air's molecules, the ice's albedo (F250) and the clouds by Slingo's and Ebert and Curry's bands (M70's KNOWN: the black body's bluer light under the air's molecules, the clouds' light from a red dwarf read as the Sun's, some 10 to 24 percent too bright for a thick cloud under 2,566 K); and with it the land's and life's own aerosols, whose share of the clear sky's light the black body's bluer light stood in for (the sea's spray alone is the model's).
- Hosts that are not stars (section 4.18; the user, 2026-12-26): brown dwarfs, white dwarfs, neutron stars and pulsars, black holes small and supermassive, and worlds between the galaxies. The kind of host, its mass and its age as inputs. Its light, size and spectrum derived from what powers it, and like any derived node open to the user. Its light through the world's life, with a remnant's years as a star and its death. All that reads the star today reads the host: the climate, the traps, the escape of the air, the tides and the wind it throws off.
- Stars late in life, and more than one host (section 4.18; the user, 2026-12-26): a list of hosts of any kind in pairs within pairs, each pair's separation and eccentricity, and which of them the world circles. Their light summed as above, their masses for its year and its tides, one age for all, gas passing from one to another, and a warning where no orbit would last.
- The magnetic field and the star's wind (the user, 2026-11-19), neither of which the model holds yet: a dipole from the dynamo its core and its heat flow allow through the body's thermal history, dying by degrees, the crust that cooled under it keeping its field (Mars's southern highlands); its tilt from the spin axis; the star's wind from its age and activity beside its XUV history; the magnetosphere's reach from the two.
- The air's own light (the user, 2026-11-19), in the sidecar, which a renderer cannot cheaply derive and ExoGen holds the makings of: its glow, a short list of emission layers, each its emitter and line, its colour, its peak height at its pressure level by the body's scale height, its thickness, its brightness and whether it glows by day, by night or at twilight, its brightness anchored on Earth's, Venus's and Mars's measured glows and scaled by its parent gas and its star's ultraviolet (the column holds no upper air: scaling laws, not photochemistry); its aurorae, the oval's latitude and width about the magnetic pole from the magnetosphere's reach, its colours by height from the air's composition and its brightness from the power the star's wind brings, quiet and active; a moon's own oval under its own field, and one under its giant's.

**Gate:** the flattening of Earth, Mars and Saturn and the three axes of Io and Mimas within their measured values' tolerance; Haumea's stretch with its distance from the measured axes recorded; Proteus flagged as not rounded and Mimas as rounded; Saturn's main rings' optical depth by radius against Cassini's occultations at the scale of its named features (the C ring, the B ring, the Cassini Division, the A ring, the Encke and Keeler gaps), Uranus's narrow rings and Jupiter's dust ring as points on the same law; a sweep of the star's distance to none along which the air snows out in the order of its frost points and nothing fails; a world about each kind of host run from its inputs alone, the host's light within a stated factor of real ones of its mass and age where any are measured; a world about a white dwarf and a red giant, and one among four hosts, run from theirs; a moon's eclipses by its giant in its year; Earth's auroral oval and its glow's layers at their measured latitudes and heights, Venus's and Mars's night glow, and none where no field and no air allow it.

**Presets:** Haumea with its ring; Saturn's rings, on a sphere until Phase 6G gives them their planet; a world about each kind of host, one of the pulsar PSR B1257+12's among them, and one about a white dwarf and a red giant.

### Phase 6G: deep atmospheres and giants (XL)

**State:** Planned.

Added 2026-11-10 (the user); after 5G's weather model, which it extends, and Phase 6R's figure.

**Builds:**
- An envelope in the body's derivation: hydrogen and helium as a layer in the mass-radius fit, their collision-induced opacity in the column, the interior's heat by mass and age.
- The column to any depth (5C's, built for it): the cloud decks where each condensable's saturation crosses the profile, their thickness and grain; the ground's part in every map weighed by the optical depth over it, the surface stages skipped by that measure alone (principle 17).
- The weather model under an interior's heat: bands by the rotation and the Rhines scale, long-lived vortices, a locked giant's day and night.
- Colours by measured end-members: the chromophores and hazes in the material system, their amounts from fields where a law is known.
- Hycean worlds and sub-Neptunes between the terrestrial bodies and the giants; the envelope's loss through the body's life, the stripped cores; the steam worlds; the decks' own light in the emissive map.
- The deuterium check: the share a body has burned by its age, its warning by degrees.

**Gate:** Jupiter, Saturn, Uranus and Neptune: their decks' pressures, their effective temperatures and interior heat, the count and width of their jets, and their look at the standard of the terrestrial gates; a sweep from an Earth-like through a hycean world and a sub-Neptune to a Jupiter along which the ground fades by degrees and no class switches; a hot Jupiter's hot spot east of its substellar point as measured; a sub-Neptune's envelope kept far from its star and lost near it, by degrees with the distance; an Earth-like moved inward past its runaway, its sea in its air.

**Presets:** Jupiter, Saturn with its rings, Uranus, Neptune, a hycean world, a sub-Neptune, a hot Jupiter.

### Phase 7: detail synthesis and studio export (L)

**State:** Planned.

**Builds:**
- Tiled detail pass that carries no physics of its own: it refines the process fields to export resolution with sub-grid roughness, grain size and micro-relief statistics conditioned on the units and fields the processes left, and may warp outlines and vary tones there (domain warping conditioned on the units, in the manner of SpaceEngine's volcanoActivity). It adds no feature and decides no material; what places or makes up the surface is a process in Phases 4 to 6, and a look that is wrong at the simulation resolution is fixed there, not here.
- Roughness, specular, normal, ambient occlusion, masks, cloud height, unit ID legend.
- The context a designer places resources by (the user, 2026-11-20; section 4.13): the units' rock in the legend, the heat flow and the heat-producing elements, the ground's ice, the water's history, the ages and the air, each named for what it is; no resource maps.
- 16k single-file and 32k tiled export, colour management options.
- Cube maps for every map (section 4.13; the user, 2026-11-10): standard and equi-angular, the APIs' face conventions and quad-sphere patches, six images, cross or strip layouts, KTX2 and DDS with mipmaps across the faces' edges. Export only: it may be taken before this phase, on the maps as they stand.
- Sequence export of epochs from the CLI and the app.
- Cloud detail recipes at export resolution, per-class export with heights, cloud type ID map, feature list, optional composite, cloud shadow bake, cloud sequences.
- Atmosphere scattering preview on the globe, driven by the derived atmosphere parameters in the sidecar. Optional and deferrable; nothing in the export depends on it.
- GPU kernels for the hot stages.

**Gate:** a 16k export of each preset completes within the time budget and shows no tile seams or pole artefacts; maps load correctly in Blender and a game engine with the documented shading setup; each preset's cube map loads as a cube map in Blender, Unity, Unreal and Godot and as six quad-sphere patches in Blender with no seam at the faces' edges or in their mipmaps, and sampled by direction agrees with its equirectangular map.

### Phase 8: vegetation and biomes (M)

**State:** Planned.

**Builds:**
- Köppen-type classification, coverage, pigment parameter, seasonal snow, biome ID map.

**Gate:** Earth-like preset biome map matches Earth's zonal distribution of forest, grassland, desert and tundra.

### Phase 9: polish and release (M)

**State:** Planned.

**Builds:**
- Preset library, the in-between worlds that need no new process among it (the user, 2026-11-10): seas of the inventory's other liquids (ammonia, nitrogen, carbon dioxide), a habitable moon of a giant under its tides and eclipses, a water world with no land.
- Documentation with references per parameter, user guide.
- UI pass.
- Test coverage.
- Builds for Windows, macOS and Linux.

### Risks and mitigations

| Risk | Mitigation |
|---|---|
| Scope | Each phase ships a usable generator. Stage interfaces are fixed in Phase 1 so phases are independent. |
| Model tuning takes longer than coding | Phase 0 notebooks settle the equations before Rust code is written. Validation gates are explicit. |
| High-resolution performance | Coarse loop plus conditioned detail; implicit erosion solver; GPU kernels in Phase 7 not before. |
| Parameter graph state management | The graph lives in the core crate with tests. The UI is a view of it. |
| GPU non-determinism | CPU path is the reference. The sidecar records the path. |
| Colour realism | Measured spectra only; curated set first; user-extensible. |
| Plate tectonics convincingness | Phase 6 is late and isolated. Earth-likes are available earlier through the primordial crust stage. |
| The widened scope (2026-11-10) | The terrestrial phases keep their order. Each new class is designed for now only where that is cheap (the column built with no ground assumed, the list of moons) and built in its own phase with its own gate; its presets join the whole-body tests only then. |

---

## 11. Decisions

The first seven resolved on 2026-10-10, the eighth on 2026-11-10, the ninth on 2026-12-26. Architecture decision records are in `docs/adr/`.

1. **Stack.** Rust with wgpu and egui. Dependencies must be GPL-3.0-compatible; the planned crates are MIT or Apache-2.0 licensed, which is compatible.
2. **Simulation grid.** Cubesphere at every resolution; a Fibonacci point set only for plates (ADR 0001).
3. **Colour management.** Linear sRGB EXR plus sRGB PNG by default, ACEScg optional.
4. **Minimum body radius for the spheroid assumption.** 400 km nominal, warning below. From Phase 6R a derived roundness check in its place (section 4.14; the user, 2026-11-10).
5. **Platform order.** Windows first, then macOS and Linux.
6. **Licence.** GPL-3.0-or-later.
7. **Name.** ExoGen. Repository: github.com/Brimfyr/ExoGen.
8. **Scope (the user, 2026-11-10).** Widened from solid-surface bodies to every body gravity has rounded, up to where a body burns its deuterium, a derived warning and no fixed mass: molten surfaces, deep atmospheres and giants, rings, equilibrium figures, and the atmosphere's profile in the sidecar (principle 17). With them the in-between worlds the list had missed: stripped cores, steam worlds, decks that shine, rogue planets and worlds under more than one light. K2-141b is the magma worlds' test body. Irregular bodies stay out, a future vision: their shape cannot be derived; carbon planets stay out for want of measured materials.
9. **Hosts (the user, 2026-12-26).** A world may have any host, several of them or none: stars at every stage of their lives, brown and white dwarfs, neutron stars and pulsars, black holes of any size, in pairs and pairs of pairs, and worlds adrift within or between galaxies. Their light is built in Phase 6R, their impacts before it with the impactor model. Where nothing is published a best estimate stands, marked as one.

---

## 12. References

Starting points, grouped by stage. Textbooks first because they cover most of the quantitative relations in one place.

**General.** Melosh, Planetary Surface Processes (2011). Melosh, Impact Cratering: A Geologic Process (1989). Turcotte and Schubert, Geodynamics (3rd ed.). Pierrehumbert, Principles of Planetary Climate (2010). Catling and Kasting, Atmospheric Evolution on Inhabited and Lifeless Worlds (2017).

**Body derivation.** Eker et al. 2018 (main-sequence mass–luminosity and mass–radius relations). Zeng, Sasselov and Jacobsen 2016 (mass-radius relations). Fortney, Marley and Barnes 2007. Peale, Cassen and Reynolds 1979 (tidal heating). Gladman et al. 1996 (locking time). Williams and Kasting 1997 (energy balance scaling).

**Cratering.** Neukum, Ivanov and Hartmann 2001 (the Moon's craters by size). Ivanov 2001 (Mars/Moon ratio). Chambers and Kanodia 2026 (how often a planet is hit). Nesvorny et al. 2017, 2023 and NEOMOD 2023 (what struck the inner planets and what strikes them now). Shannon et al. 2016 (how planets clear their rubble). Wyatt et al. 2007 (how belts grind down). Horner and Jones 2008 (giants and belts). Roig and Nesvorny 2020 (Ceres and Vesta). Zahnle, Schenk, Levison and Dones 2003 (outer solar system rates). Holsapple 1993 (scaling). Collins, Melosh and Marcus 2005 (impact effects equations). Pike 1977, 1980, 1988 (morphometry: Moon, Mercury). Bray et al. 2008, 2025 and Williams and Zuber 1998 (how deep craters and basins stand). Schenk 2002 (icy satellite morphology transitions). McGetchin, Settle and Head 1973 (ejecta thickness). Fassett and Thomson 2014 (diffusional degradation). Head et al. 2010 (lunar crater database). Robbins and Hynek 2012 (Mars crater database). Melosh and McKinnon 1978 (multi-ring basins).

**Tectonics and volcanism.** Byrne et al. 2014 (Mercury contraction). Watters et al. (lobate scarps). Banerdt, Golombek and Tanaka 1992 (Tharsis stress and faulting). Andrews-Hanna, Zuber and Banerdt 2008 (Borealis basin). Wieczorek and Phillips 1998 (lunar crust and maria). Parsons and Sclater 1977 and Stein and Stein 1992 (seafloor age-depth). Cortial, Peytavie, Galin and Guérin 2019 (Procedural Tectonic Planets). Viitanen 2012 (PlaTec). Greenberg et al. 1998 (Europa tidal cracking). Pappalardo et al. 1998 (Ganymede grooved terrain). Schenk and Bulmer 1998 (Io mountains). Spencer et al. 2006 (Enceladus south polar terrain).

**Climate and surface processes.** North 1975 (energy balance model). Held and Hou 1980 (Hadley circulation). Whipple and Tucker 1999 (stream power). Braun and Willett 2013 (implicit O(n) erosion solver). Barnes, Lehman and Mulla 2014 (priority flood). Cordonnier et al. 2016 (large-scale terrain with uplift and erosion). Iversen and White 1982 (threshold friction speed). Lorenz et al. 2006 (Titan dunes). Hayes 2016 (Titan lakes). Bertrand and Forget 2016 (Pluto volatile cycle). Earle et al. 2017 (Pluto volatile transport). Hynek, Beach and Hoke 2010 (Mars valley networks).

**Weather and clouds.** Vallis, Atmospheric and Oceanic Fluid Dynamics (2nd ed.). Phillips 1954 (two-layer model). Williamson et al. 1992 (shallow-water test cases on the sphere). Ronchi, Iacono and Paolucci 1996 (cubed-sphere shallow water). Showman and Polvani 2011 (superrotation under day-night forcing in shallow water). Penn and Vallis 2017 (shallow-water model of locked and unlocked terrestrial planets). Haqq-Misra et al. 2018 (circulation regimes of locked planets). Yang, Cowan and Abbot 2013 (substellar cloud shield). Rossow and Schiffer 1999 (ISCCP cloud climatology). Clancy et al. 1996 (Mars aphelion cloud belt). Fukuhara et al. 2017 (Venus stationary bow wave). Rodriguez et al. 2009 (Titan cloud distribution). de Kok et al. 2014 (Titan south polar HCN ice cloud). Vinatier et al. 2018 (Titan benzene ice clouds). Soderblom et al. 1990 (Triton plumes). Abbot, Voigt and Koll 2012 (clouds on a snowball planet). Lobo et al. 2023 (locked desert planets).

**Materials.** Kokaly et al. 2017 (USGS Spectral Library v7). RELAB spectral database. Hapke 2012 (Theory of Reflectance and Emittance Spectroscopy). Pope and Fry 1997 (water absorption). Bruneton and Neyret 2008 (precomputed atmospheric scattering).

**Figures (section 4.14).** Chandrasekhar 1969 (Ellipsoidal Figures of Equilibrium). Tricarico 2014 (multi-layer hydrostatic figures). Thomas 2010 (the Saturnian moons' shapes). Ortiz et al. 2017 (Haumea's size, shape and ring). Dunham, Desch and Probst 2019 (Haumea's shape and internal structure).

**Molten surfaces (section 4.15).** Léger et al. 2011 (CoRoT-7b as a lava-ocean planet). Schaefer and Fegley 2009 (silicate vapour atmospheres). Kite, Fegley, Schaefer and Gaidos 2016 (atmosphere-interior exchange on hot rocky exoplanets). Nguyen et al. 2020 (K2-141b's atmosphere). Essack, Seager and Pajusalu 2020 (lava's low albedo). Hu et al. 2024 (55 Cancri e's secondary atmosphere). Zieba et al. 2022 (K2-141b's phase curves). Kreidberg et al. 2019 (LHS 3844b, a bare rock). Zhang et al. 2024 (GJ 367b, dark, hot and airless). Elkins-Tanton 2008, 2012 (magma ocean solidification). Hamano, Abe and Genda 2013 (two types of terrestrial planet on solidification).

**Deep atmospheres and giants (section 4.16).** Lopez and Fortney 2014 (mass-radius with envelopes). Madhusudhan, Piette and Constantinou 2021 (hycean worlds). Ackerman and Marley 2001 (cloud decks). Sudarsky, Burrows and Pinto 2000 (giants' albedo classes). Scott and Polvani 2008 (equatorial superrotation in shallow water). Lian and Showman 2010 (jets from moist convection). Carlson et al. 2016 (a candidate chromophore for Jupiter). Irwin et al. 2022 (the ice giants' hazes and colours). Spiegel, Burrows and Milsom 2011 (the deuterium-burning mass by composition). Fulton et al. 2017 (the gap in small planets' radii). Owen and Wu 2017 (the evaporation valley). Stevenson 1999 (liquid under a rogue planet's hydrogen air).

**Rings (section 4.17).** Goldreich and Tremaine 1982 (the dynamics of planetary rings). Colwell et al. 2009 (the structure of Saturn's rings). Cuzzi and Estrada 1998 (pollution and colour by infalling dust). Salmon et al. 2010 (viscous spreading). Burns et al. 1999 (Jupiter's dust rings from its small moons). Braga-Ribas et al. 2014 (Chariklo's rings). Morgado et al. 2023 (Quaoar's ring outside its Roche limit).

**Hosts that are not stars (section 4.18).** Barnes and Heller 2013 (planets of cooling white and brown dwarfs). Phillips et al. 2020 (brown dwarfs' cooling, 0.001 to 0.075 solar masses). Bédard et al. 2020 (white dwarfs' cooling). Veras 2016 (planetary systems after their star's death). Koester, Gänsicke and Farihi 2014 (debris at young white dwarfs). Patruno and Kama 2017 (neutron stars' planets and their airs). Hansen, Shih and Currie 2009 (how the pulsar planets formed). Shannon et al. 2013 (a belt about a pulsar). Wada, Tsukamoto and Kokubo 2019, 2021 (planets about supermassive black holes). Schnittman 2019 (light close to one). Hadden and Wu 2025 (how slowly planets are thrown out). Choi et al. 2016 (stars from their contraction to white dwarfs). Holman and Wiegert 1999 (which orbits last in and about a pair). Mardling and Aarseth 2001 (the same for three). Hinkle et al. 2025 (T Coronae Borealis). Sigurdsson et al. 2003 (the planet about a pulsar and a white dwarf). Cuntz et al. 2022 (planets in systems of three stars and more).

**Atmosphere profiles (section 4.13).** US Standard Atmosphere 1976. Seiff et al. 1985 (VIRA). Fulchignoni et al. 2005 (Huygens's descent profile). Seiff et al. 1998 (the Galileo probe's profile). Bodhaine et al. 1999 (Rayleigh optical depth). Robinson and Catling 2012 (an analytic radiative-convective model).

**Prior art to study.** tectonics.js, PlaTec and WorldEngine, Songs of the Eons, FastScape, SpaceEngine, Gaea and World Machine (for export conventions studios expect).
