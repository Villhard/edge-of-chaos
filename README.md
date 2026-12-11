# Edge of Chaos

An autonomous 2D Particle Life terrarium and evolutionary MAP-Elites universe explorer in C.

**[Open the live terrarium](https://villhard.github.io/edge-of-chaos/)**

![Atlas of 12 discovered Particle Life universes](atlas.png)

## What is this?

In standard Particle Life, a 2D universe of 6 particle species is governed by an asymmetric $6 \times 6$ radial interaction matrix. Most random matrices collapse into either a boiling gas or a frozen crystal. A thin slice in between - the *edge of chaos* - spontaneously produces multi-layered cells, ciliated eukaryotes, self-propelled segmented gliders, and predator-prey ecosystems.

This project expands those edges of chaos along four axes:

1. **Extended Particle Interactions & Per-Species Physics (`sim.c` & `index.html`)**
   - **Per-species physical traits**: each of the 6 colors has its own mass (coupled to visual radius `sqrt(mass)`), viscosity/friction, perception radius (`0.74-1.0 * R_MAX`), and repulsion core width (`beta` offset) - interpolated smoothly during drift and mutated alongside the interaction matrix.
   - **Transverse chiral spin (`chi[6]`)**: adds a per-species perpendicular force $\chi_a H(q)(-u_y, u_x)$, unlocking spinning pairs, spiral galaxies, and counter-rotating turbines.
   - **Cyclic contact reactions (`lambda`)**: particles within $0.5\,R_{\max}$ probabilistically convert to the next species $(a+1)\bmod 6$, producing traveling color waves and reaction-diffusion rings on top of living clusters.
   - **Temporary valence-limited elastic springs (`spring`)**: mutually attracting particles within capture distance form up to 400 damped elastic bonds (valence `<= 2`, lifetime 1.5-4 s) that stretch into chains, loops, and snap back when overextended.
   - **Selective velocity alignment (`align`)**: order-independent double-buffered flocking where each species aligns with its own kind (`1.0`) and the next species in the cycle (`0.35`), turning swirls into coherent shoals and counter-flowing lanes.
   - **Swarmalator firefly phases (`phase`)**: Kuramoto phase-coupled oscillators with Sakaguchi lag modulate pairwise attraction `aij * (1 + PJ * cos(Δθ))` and emit rare, sharp bioluminescent flashes `(0.5 + 0.5*cos θ)^32` as slow phase waves sweep across clusters.
   - **Quorum-gated colony breathing (`quorum`)**: smoothed local autoinducer density with hysteresis (`qOn`/`qOff`) and neighbor relay flips dense colonies into an inverted-adhesion/spinning phenotype with subtle colonial rings, making clusters self-limit, breathe, and bud.
2. **High-Performance WebGL1 Engine & Visual Biomes (`index.html`)**
   - **10,000 micro-particles at 60 FPS**: single-draw-call WebGL1 `gl.POINTS` + `gl.LINES` renderer with a persistent multiplicative trail FBO (`preserveDrawingBuffer: false`, vignette in blit shader), fixed 60 Hz simulation step, and an adaptive similarity-scaling governor (`capPerCell` 24 -> 16, then `Nact` 10000 -> 2500 keeping $N \pi R^2$ invariant).
   - **Half-pair specialized LUT kernels**: Newton's 3rd law over 5 forward cells, interleaved per-species `RA` lookup tables (`[REP, ATT]`, zero `sqrt`/division in the hot loop), early-exit `d2 >= R2` corner culling, dynamic grid `G = floor(1/R_MAX)`, and runtime-specialized kernels per active channel mask.
   - **10 curated biome palettes** (*Abyssal*, *Dark-field*, *Thermal*, *Ink & Gold*, *Herbarium*, *Aurora*, *Biolume*, *Volcanic*, *Porcelain*, *Ultraviolet*) with gamma-space color interpolation, per-biome trail exposure, and glow intensity.
   - **Museum installation chrome**: full-bleed silent canvas with no settings panels or audio, a 1px drift hairline, and automatic idle fade-out of both UI and cursor.
3. **Autonomous Choreographer, 7 Drift Modes & 8 Mutation Operators (`index.html`)**
   - **Homeostasis without resets**: decomposes the base matrix into symmetric (cohesive) and antisymmetric (active) parts `S + A`, senses live temperature, spatial dispersion, and novelty, and rescues the universe from crystallization, gas, or boiling via climate regulation, targeted species mutation, and local shock pulses.
   - **Incommensurate climate cycles & Serendipity lock**: slow prime-period waves (61-254 s) breathe `R_MAX`, `BETA`, `FRICTION`, `FORCE_SCALE`, and asymmetry over hours without repeating, automatically slowing transitions when an unexpectedly lively hybrid emerges mid-drift.
   - **7 Drift Modes** (rotated automatically between worlds):
     - *Succession*: staggered species-by-species ecological transition (pioneer species first, climax species last).
     - *Symmetry*: mid-transition matrix breathes toward symmetric cohesion before reopening into predator-prey dynamics.
     - *Vortex*: counter-rotating chiral spin and flocking swell through the middle of the transition and unwind into the target world.
     - *Detour*: quadratic Bézier trajectory curving through a third intermediate world to spawn transient chimeras.
     - *Pulse*: oscillating drift curve paired with quorum breathing.
     - *Core First*: diagonal self-adhesion (organism shape) transforms first, followed by inter-species links.
     - *Trophic Flip*: antisymmetric predator-prey relations invert smoothly mid-flight before settling.
   - **8 Evolutionary Mutation Operators** (triggered via `M`/`Mutate` and automatically on ~30% of drifts):
     - *Point Drift*, *Trophic Flip*, *Species Swap*, *Chiral Spin*, *Hybrid Cross* (species crossover with another world), *Symbiosis* (cyclic chains + elastic springs), *Quorum Bloom* (mass/reach contrast + cellular breathing), and *Crystallize* (pruning weak links).
4. **Evolutionary Search (`sim.c`)**
   - Fast C engine with `10x10` toroidal spatial hashing, 8 structured matrix families (including chiral turbines, core-shell vesicles, and reactive waves), vorticity metrics (`curl_abs`, `curl_coh`), and a **MAP-Elites** evolutionary archive with crossover and an anti-monoculture genomic novelty guard.

## Discovered Specimens (16 Worlds)

- **#1-6**: discovered via random search across 160 matrices.
- **#7-9**: evolved via **MAP-Elites** across 25 behavioral niches (lifting peak fitness from `1.06` to `1.29`).
- **#10-12**: discovered with the extended chiral spin (`chi`) and cyclic reaction (`lambda`) physics.
- **#13-16**: composed archetypes showcasing counter-rotating vortices, spring-quorum siphonophores, pulsing jellyfish, and spiral reaction-chase rings.

| # | Specimen | Origin | Notes |
|---|----------|--------|-------|
| 1 | **Diatoma Cosmica** | `seed 147` / cohesive | Crystalline multi-layered diatoms with outer shells alongside paired 3-stage rockets. |
| 2 | **Trilobita Glider** | `seed 23` / cohesive | Stable 3-segment gliders (coral-cyan-violet) cruising past armored comet cells. |
| 3 | **Ciliata Violacea** | `seed 150` / sparse | Violet spherical eukaryotes fringed with green cilia orbiting unstable glowing cores. |
| 4 | **Medusa Abyssalis** | `seed 48` / chiral | Deep-sea reef of tentacled jellyfish, siphonophores, and darting shoals. |
| 5 | **Serpens Aleatoria** | `seed 61` / uniform | Pure unconstrained random matrix that spontaneously assembled a giant two-tone leviathan. |
| 6 | **Vermis Striata** | `seed 122` / sparse | Top random-search universe: striped segmented caterpillars, curved violet comets, and cellular rings. |
| 7 | **Corallium Micra** | `MAP-Elites` / slow niche | Shimmering meadow of slow cyan coral polyps and amber micro-colonies (`speed=0.031`). |
| 8 | **Lotus Annulatus** | `MAP-Elites` / crystal niche | Glowing green-gold worms in cyan force rings alongside drifting violet-coral lotus buds. |
| 9 | **Mandibula Apex** | `MAP-Elites` / top score `1.29` | Highest-scoring evolved organism: an armored predator with a golden core, pink mandibles, and cyan shell. |
| 10 | **Turbina Spiralis** | `seed 76` / chiral-skew | Rotating spiral galaxies and vortices driven by transverse spin (`curl=3.80`, `ccoh=0.90`). |
| 11 | **Chroma Unda** | `seed 47` / reaction-wave | Contact species conversion (`lambda=0.030`) creating color-shifting spheres and concentric planetary rings. |
| 12 | **Vesicula Duplex** | `seed 30` / core-shell | Chiral core-shell vesicles and twin comet ribbons weaving living knots. |
| 13 | **Vortex Chiralis** | archetype / counter-spin | Alternating chiral vortices coupled with selective flocking lanes. |
| 14 | **Siphonophora** | archetype / spring-quorum | Long colonial chains held by elastic bonds with self-limiting quorum breathing. |
| 15 | **Aurelia Pulsa** | archetype / quorum-phase | Pulsing jellyfish colonies with rare bioluminescent phase waves. |
| 16 | **Nautilus Gyra** | archetype / spiral-chase | 6-species cyclic pursuit with chiral spin and contact conversion (`lambda=0.026`). |

## Interaction

- **Drag** on the canvas to attract particles (`Shift` or right-drag to repel).
- **`Space`** pause/resume · **`M`** nudge mutation · **`R`** respawn · **`Share`** copy a compact `#m=...` moment link · **`PNG`** save a frame.

## Explore & Evolve Locally

Requires any C compiler (`clang` or `gcc`) and optionally `ffmpeg` to convert PPM frames to PNG:

```bash
clang -O3 -march=native sim.c -lm -o sim

# Random search across all 8 families (or only exotic chiral/vesicle/reactive families)
./sim explore 160 | sort -t= -k4 -nr | head -n 20
./sim explore 96 exotic | sort -t= -k4 -nr | head -n 20

# MAP-Elites evolutionary search across 25 behavioral niches
./sim evolve 280

# Render a seed or an evolved 36-float matrix
./sim render 76 7 specimen.ppm
./sim render-matrix evolved.ppm <36 floats...>
ffmpeg -y -i specimen.ppm specimen.png
```

## Origin

Built during a "day off" given to an AI agent to explore whatever it wanted.

## License

MIT
