# The executable model

The model is a sphere of observers, each one an echosahedron: an icosahedral cell with twelve ports. Neighbouring
cells compare small whole numbers, even them out and write down what they learned. They follow one fixed rule. The
current reference rule is version 5 of [the reciprocal seam law](candidate_laws/reciprocal_seam_v5/README.md), and new
and modified laws are being researched. What the sphere settles on is its history, and every result in this folder is
a statement about what named observers on that sphere record and compare.

We are searching for the law whose observers record exactly what we experience and measure, in the holographic space
that they reconstruct from their records. That law must both produce exactly the measured particle spectrum and meet
all 31 [OpenWave](https://github.com/openwave-labs/openwave) criteria. The observers of the reference law reconstruct
a four-dimensional de Sitter spacetime with gravity. Among the lasting excitations they record, we do not detect the
measured particle spectrum.

| Folder | What it holds |
| --- | --- |
| [candidate_laws/reciprocal_seam_v5/](candidate_laws/reciprocal_seam_v5/README.md) | the law: [specification](candidate_laws/reciprocal_seam_v5/SPEC.md), implementation, archive readers, the holographic reconstruction and the [scorecard](candidate_laws/reciprocal_seam_v5/SCORECARD.md) |
| [candidate_laws/paired_seam/](candidate_laws/paired_seam/README.md) | an experimental law in which two neutral pairs give observers a local clock and a way to compare separation costs |
| [executable_model/](executable_model/README.md) | the fixed cell, the spheres of 20, 80 and 320 cells, their rotations and the level 202 census |
| [evaluation/](evaluation/README.md) | the evaluator that checks the cell and the seam rule and writes the scorecard |
| [cosmology.py](cosmology.py) | the level 202 sphere read as the observers' horizon |

## Run it

```sh
pip install -r requirements.txt
python -m model                          # the law against its stored readings
python -m model --full                   # recompute every result, the four complete spheres included
python -m model --level 1 --observer 0   # the home journal of observer 0 on the level 1 sphere
python -m model evaluate                 # the scorecard: live checks, then the assessment
python -m model evaluate --criterion G2  # the requirement, grade and evidence of one row
python -m model carrier                  # the checks of the fixed carrier
python -m model cosmology                # the level 202 vacuum values
python -m pytest -q model                # every test
```

## The level 202 sphere

The sphere of our Universe has exactly 20 × 4²⁰² cells. With the area of one cell and the whole screen read as the
observers' de Sitter horizon, both supplied, the screen area A ≈ 3.52057 × 10⁵³ m² gives Λ = 12π/A ≈
1.070823 × 10⁻⁵² m⁻² and a vacuum rate of 55.26745 km/s/Mpc. With the measured matter share 0.3153 the present rate is
66.7912 km/s/Mpc. The neighbouring levels 201 and 203 double or halve the vacuum rate, so a rough measurement picks the
level and sharper ones test the value. With galaxy distances added, the predicted vacuum density lies 4.28 standard
deviations below the joint microwave and distance fit. [Calculation](cosmology.py) ·
[Paper](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf)

## Clocks and what is supplied

No result here uses a global clock. Each clock is a named observer's own count of its records, and a duration needs that
observer's calibrated clock. The makers of each construction supply, and list beside each result, the preparation,
the enrollment and the sealed priority, the declared charge table, the declared face step of the screen field, and the
calibrations of ruler, distance and clock. The scorecard names the open link of every row.
