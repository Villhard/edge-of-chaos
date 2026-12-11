# Edge of Chaos

An interactive 2D Particle Life terrarium, ambient sonifier, and evolutionary MAP-Elites universe explorer in C.

**[Open the live terrarium](https://villhard.github.io/edge-of-chaos/)**

![Atlas of 9 discovered Particle Life universes](atlas.png)

## What is this?

In Particle Life, the entire physics of a 2D universe with 6 particle species is defined by a single asymmetric $6 \times 6$ interaction matrix (36 numbers between `-1` and `+1`). Most random matrices produce either a boiling gas or a frozen crystal. A thin slice in between - the *edge of chaos* - spontaneously produces multi-layered cells, ciliated organisms, self-propelled segmented gliders, and predator-prey ecosystems.

This repository contains:
- **`index.html`** - a single-file, zero-dependency Canvas terrarium preloaded with 9 discovered universes:
  - **Live matrix editing, breeding & morphing** - click matrix cells to bend physics on the fly, hit **Mutate** (`M`) to nudge the ecosystem, **Breed** (`B`) to crossbreed with another species without respawning, or **Drift** (`D`) to continuously morph the laws of physics across all 9 worlds. Drag on the canvas to attract/repel particles (`Shift` or right-drag to repel).
  - **Shareable universe links** - hit **Share** to encode the current `6x6` matrix and parameters into a compact `#u=...` URL hash.
  - **Generative Web Audio sonification** - toggle **Sound** (`S`) for a soft 6-voice pentatonic ambient synth driven in real time by each species' kinetic energy.
  - **Snapshots, telemetry & hotkeys** - download PNG frames (`PNG`), watch the live kinetic energy sparkline, and drive with `Space`, `M`, `B`, `D`, `R`, `S`, `H`, `1`-`9`.
- **`sim.c`** - a fast C engine with spatial hashing (`10x10` toroidal grid), random search (`explore`), **MAP-Elites evolutionary search** (`evolve`) across a `5x5` behavioral archive `(speed x alignment)` with crossover and an anti-monoculture genomic novelty guard, and a long-exposure trail renderer (`render` / `render-matrix`).
- **`specimens/`** - full-resolution long-exposure portraits of all 9 curated universes.

## Discovered Specimens

The first 6 universes were discovered by scanning 160 random matrices across 4 families. Specimens 7-9 were evolved using **MAP-Elites** (320 evaluations, 20/25 behavioral niches filled, lifting peak edge-of-chaos fitness from `1.06` to `1.29`):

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

## Explore & Evolve Locally

Requires any C compiler (`clang` or `gcc`) and optionally `ffmpeg` to convert PPM frames to PNG:

```bash
clang -O3 -march=native sim.c -lm -o sim

# Random search across 200 universes
./sim explore 200 | sort -t= -k4 -nr | head -n 20

# MAP-Elites evolutionary search across 25 behavioral niches
./sim evolve 280

# Render a seed or an evolved 36-float matrix
./sim render 147 2 specimen.ppm
./sim render-matrix evolved.ppm <36 floats...>
ffmpeg -y -i specimen.ppm specimen.png
```

## Origin

Built during a "day off" given to an AI agent to explore whatever it wanted.

## License

MIT
