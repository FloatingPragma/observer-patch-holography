# The fixed carrier

[Run a candidate or write your own law](RUN.md) · [Editable example](example.py)

The fixed cell and the spheres of the executable model. [Model authors and audit](../README.md#executable-model-authors)

| File | What it fixes |
| --- | --- |
| [carrier.py](carrier.py) | one cell, the echosahedron: 12 ports, 30 seams and 20 faces with the incidence of the icosahedron; the spheres of 20, 80 and 320 cells, in which every cell is complete and external seams join three ports of each cell; the checks of these facts |
| [validation.py](validation.py) | counts the external ports of every cell and checks the labelled seam list of each sphere against its registered digest |
| [carriers/](carriers/) | the sphere arrays `FEDERATION_LEVEL{0,1,2}.npz` and `CELL.npz`, one cell with its seams and its 120 wedges |
| [symmetry.py](symmetry.py) | the sixty rotations of the cell as port permutations, and the incidence of ports, seams and wedges |
| [spherical_carrier.py](spherical_carrier.py) | the census of the level 202 sphere, 20 × 4²⁰² cells |
| [refinement.py](refinement.py) | a reader for a supplied L0–L7 refinement at its deposited SHA-256 |
| [laws.py](laws.py) | loads the law that `python -m model` runs, the [Unison Spindle law](../candidate_laws/unison_spindle/README.md) |
| [spindle.py](spindle.py) | settles the stored Spindle runs again by the law's own repair, compares `home.json` byte for byte and the receipts of home 0 and the last home with the manifest, and the floating-point arrays on request |

Port `12 k + j` of a sphere is port `j` of cell `k`, and every cell keeps its 30 seams with the labelling of
`CELL_SEAMS`. Ports, seams and cells are computational architecture and no physical space: space is how observers
read their records.

```sh
python -m model            # settle the eight stored Spindle runs again and compare them with the records
python -m model --arrays   # compare the floating-point arrays too; they depend on the linear algebra library
python -m model carrier    # the checks of the fixed carrier
```

Large runs can supply a refinement file from Openwave revision `b189afa2420912c02e2ab5cee9808490ee6dd4d9`. The reader
checks the file's SHA-256 for the requested level, the three gateways per cell and, at levels 0 through 2, every
labelled external seam against the bundled sphere.

```python
from model.executable_model.refinement import load_refinement

board = load_refinement("simulation/carriers/FEDERATION_LEVEL7.npz", level=7)
assert board.cells == 327_680 and board.external.shape == (491_520, 2)
```
