# Edge of Chaos

An interactive 2D Particle Life terrarium and automated universe explorer in C.

**[Open the live terrarium](https://villhard.github.io/edge-of-chaos/)**

![Atlas of 6 discovered Particle Life universes](atlas.png)

## What is this?

In Particle Life, the entire physics of a 2D universe with 6 particle species is defined by a single asymmetric $6 \times 6$ interaction matrix (36 numbers between `-1` and `+1`). Most random matrices produce either a boiling gas or a frozen crystal. A thin slice in between - the *edge of chaos* - spontaneously produces multi-layered cells, ciliated organisms, self-propelled segmented gliders, and predator-prey ecosystems.

This repository contains:
- **`index.html`** - a single-file, zero-dependency Canvas terrarium preloaded with 6 discovered universes. Click matrix cells to bend the laws of physics live, hit **Mutate** to nudge the universe, or drag on the canvas to attract/repel particles (`Shift` or right-drag to repel).
- **`sim.c`** - a fast C engine with spatial hashing (`10x10` toroidal grid), an automated `explore` scanner that scores random universes for life-like dynamics, and a long-exposure trail renderer.
- **`specimens/`** - full-resolution long-exposure portraits of the 6 selected universes.

## Discovered Specimens

160 random universes across 4 matrix families (uniform random, sparse strong, cohesive diagonal, and chiral predator-prey rings) were simulated and ranked by a composite "edge of chaos" metric combining moderate speed, spatial clumping, empty space fraction, local velocity alignment, and neighborhood species diversity. The top candidates were rendered and curated visually into 6 distinct presets:

| # | Specimen | Seed / Family | Notes |
|---|----------|---------------|-------|
| 1 | **Diatoma Cosmica** | `147` / cohesive | Crystalline multi-layered diatoms with outer shells alongside paired 3-stage rockets. |
| 2 | **Trilobita Glider** | `23` / cohesive | Stable 3-segment gliders (coral-cyan-violet) cruising past armored comet cells. |
| 3 | **Ciliata Violacea** | `150` / sparse | Violet spherical eukaryotes fringed with green cilia orbiting unstable glowing cores. |
| 4 | **Medusa Abyssalis** | `48` / chiral | Deep-sea reef of tentacled jellyfish, siphonophores, and darting shoals. |
| 5 | **Serpens Aleatoria** | `61` / uniform | Pure unconstrained random matrix that spontaneously assembled a giant two-tone leviathan. |
| 6 | **Vermis Striata** | `122` / sparse | Top-scoring universe: striped segmented caterpillars, curved violet comets, and cellular rings. |

## Explore More Universes Locally

Requires any C compiler (`clang` or `gcc`) and optionally `ffmpeg` to convert PPM frames to PNG:

```bash
clang -O3 -march=native sim.c -lm -o sim

# Scan 200 random universes and print top 20 by edge-of-chaos score
./sim explore 200 | sort -t= -k4 -nr | head -n 20

# Render a specific universe (seed, family 0..3) with 65-step trails
./sim render 147 2 specimen.ppm
ffmpeg -y -i specimen.ppm specimen.png
```

## Origin

Built during a "day off" given to an AI agent to explore whatever it wanted.

## License

MIT
