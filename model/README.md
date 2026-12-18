# The executable model

The model is a sphere of observers, each one an echosahedron: an icosahedral cell with twelve ports. Neighbouring
cells compare small whole numbers, even them out and write down what they learned. They follow one fixed rule. The
reference rule is the [Unison Arc law](candidate_laws/unison/round_screen/README.md), and other laws are under
investigation. What the sphere settles on is its history, and every result in this folder is a statement about what
named observers on that sphere record and compare.

We are searching for the law whose observers record exactly what we experience and measure, in the holographic space
that they reconstruct from their records. That law must both produce exactly the measured particle spectrum and meet
all 31 [OpenWave](https://github.com/openwave-labs/openwave) criteria. The final law, the one that unifies the theory
and discharges all premises, has not been found. The search for that law is work in progress. The reference law lets
its observers use effective 2+1D quantum fields as descriptions of their observations, and it admits a conditional
holographic de Sitter reconstruction. Among its records we do not detect the measured particle spectrum.

| Folder | What it holds |
| --- | --- |
| [candidate_laws/](candidate_laws/README.md) | the reference law, [Unison Arc](candidate_laws/unison/round_screen/README.md), with its [specification](candidate_laws/unison/SPEC.md) and [premises](candidate_laws/unison/PREMISES.md), and the laws under investigation |
| [executable_model/](executable_model/README.md) | the fixed cell, the spheres of 20, 80 and 320 cells, their rotations and the level 202 census |
| [evaluation/](evaluation/README.md) | the evaluator that checks a law against its assessment and writes its scorecard |
| [cosmology.py](cosmology.py) | the level 202 sphere read as the observers' horizon |

## Run it

```sh
pip install -r requirements.txt
# the reference law: its tests, then a fresh settlement of a sphere of 1,280 homes
python -m pytest -q model/candidate_laws/unison
python -B -m model.candidate_laws.unison.round_screen.spectra.campaign 3 1804 /tmp/arc-repeat
python -m model                          # settle the reference runs again and compare every record byte for byte
python -m model carrier                  # the checks of the fixed carrier
python -m model cosmology                # the level 202 vacuum values
python -m pytest -q model                # every test
```

## The level 202 sphere

The sphere of our Universe has exactly 20 × 4²⁰² cells. With the area of one cell fixed by the electromagnetic coupling and the whole
screen read as the observers' de Sitter horizon, the screen area A ≈ 3.52057 × 10⁵³ m² gives Λ = 12π/A ≈
1.070823 × 10⁻⁵² m⁻² and a vacuum rate of 55.26745 km/s/Mpc. With the measured matter share 0.3153 the present rate is
66.7912 km/s/Mpc. The neighbouring levels 201 and 203 double or halve the vacuum rate, so a rough measurement picks the
level and sharper ones test the value. With galaxy distances added, the predicted vacuum density lies 4.28 standard
deviations below the joint microwave and distance fit. [Calculation](cosmology.py) ·
[Paper](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf)

## Clocks and what is supplied

No result here uses a global clock. Each clock is a named observer's own count of its records, and a duration needs that
observer's calibrated clock. On the reference law the makers supply, and list beside each result, the round metric of
the screen, the pin value, the instrument precision, the full enrollment of the homes, the thermal opening and the
action unit. Pulses, probes and mirrors are recorded experimental operations, and one Planck time per active write is a
unit convention. The decoders use the mode shapes of the round chart. The
[premises of Unison Arc](candidate_laws/unison/round_screen/README.md#what-the-premises-support) name the open link of
every premise.
