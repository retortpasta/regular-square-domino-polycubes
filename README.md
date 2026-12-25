# Balanced square-and-domino polycubes with manifold boundary

**Yusuke Saito** · December 26, 2026 · Unrefereed preprint

[Paper (PDF)](paper/main.pdf) · [日本語解説](README.ja.md) · [All 2,278 representatives](data/minima.jsonl) · [Area census](data/census.csv)

How few faces of each kind can a polycube have if every face is a square or a domino, the counts are equal, and the boundary is a surface without self-contacts?

**The minimum is 48 of each. The least volume is 36 cubes.** Every shape attaining the face minimum has a connected boundary of genus one. The same 96 faces can enclose three different volumes.

![Three minimizers with 36, 40 and 44 cubes. Blue faces are squares and orange faces are dominoes.](assets/gallery.png)

| Volume and 3D model | Up to translation | Up to proper rotation and translation | Including reflections |
| --- | ---: | ---: | ---: |
| [36 cubes](assets/volume-36.stl) | 92,118 | 3,944 | 2,150 |
| [40 cubes](assets/volume-40.stl) | 4,464 | 186 | 114 |
| [44 cubes](assets/volume-44.stl) | 252 | 17 | 14 |
| **Total** | **96,834** | **4,147** | **2,278** |

## What changes when the boundary must be a surface?

The [June 2014 Math Magic problem](https://erich-friedman.github.io/mathmagic/0614.html), posed by George Sicherman, asks about balanced polycubes with prescribed face areas. The [earlier paper](https://github.com/retortpasta/square-domino-polycubes) gives the unrestricted minimum of 14 for areas one and two. That example has two edges with four incident boundary squares. The earlier paper also gives a regular example with 48 of each and leaves its optimality open. This work resolves that additional question.

A polycube is face-connected. A face is a maximal edge-connected patch of exposed unit squares in one plane with the same outward normal. Blue and orange mark areas one and two respectively. Every boundary point must have a disk neighborhood. We check the vertex links, so two sheets touching only at a vertex are also excluded. Tunnels are allowed. The search does not assume a particular genus or exclude cavities in advance.

## Build a minimum example

![The bottom two layers and top two layers each contain four cells. The middle layer contains a square ring and eight outer cells.](assets/layers.png)

Stack the left layer twice, the middle layer once and the right layer twice. The middle has 20 cubes and the other layers have four each. The four orange hubs in the middle are completely covered. Twelve pairs of consecutive nonhub cubes each expose four dominoes. The remaining 48 exposed squares are singletons.

With $V$ cubes a connected solid has at most $4V+2$ exposed unit squares. The face minimum requires $48+2\\cdot48=144$ of them, so at least 36 cubes are necessary. Section 2 of the paper derives all 92,118 translation classes of volume 36 from rectangles with sides two or three and a choice of arms to extend.

## How the lower bound was checked

The search enumerates regular polycubes with square and domino faces and surface area at most 144. It uses local conditions at vertices, excludes straight triples of exposed squares, and counts occupied runs along coordinate lines to bound the final area. Among 34,332,907 translation classes, none is balanced below area 144. Of the 885,654 at area 144, exactly 96,834 are balanced.

Two C++ builds share the recursion but change the vertex test, run count, branch order and seam direction. Both recover the same histogram and catalogue. A separate Python program flood-fills the faces and checks the links, topology and symmetries of every representative. This is a computer-assisted proof. Checking the supplied examples alone does not establish the lower bound.

## Reproduction

Use Python 3.10 or newer. The following checks use the standard library.

```sh
python3 check.py
python3 family.py
python3 meshes.py
```

For the full searches use Bash, GNU xargs and a C++17 compiler with 128-bit integer support on a 64-bit Linux system. Each run processes 64 disjoint parts of the decision tree. Set JOBS to control concurrent processes.

```sh
JOBS=4 bash reproduce.sh
JOBS=4 bash reproduce.sh audit
```

To regenerate the data in a working copy, run the following commands from the repository root.

```sh
c++ -O3 -std=c++17 surface.cpp -o /tmp/regular-census
/tmp/regular-census 144 > /tmp/regular.log
python3 check.py --write /tmp/regular.log
```

Each line of [minima.jsonl](data/minima.jsonl) contains the sorted lower corners of the cubes in lattice units, the number of translation classes in the full orbit (`fixed`), whether the orbit splits into a chiral pair (`chiral`), and the Euler characteristic of the boundary (`chi`). The [CSV](data/census.csv) includes unbalanced shapes. A zero means no eligible solid at that area.

Run `python3 models.py` with NumPy and Matplotlib to regenerate the figures and meshes. Each STL uses 10 mm per cube edge. To rebuild the manuscript, run `pdflatex main.tex` twice from the paper directory.

## Credits

OpenAI Codex assisted with the proof, computation, software, figures and manuscript. Code is released under the [MIT License](LICENSE). Text, data, figures and models are under [CC BY 4.0](LICENSE-docs).
