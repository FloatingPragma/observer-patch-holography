# The executable model

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

The model is a sphere of observers, each one an echosahedron: an icosahedral cell with twelve ports. Neighbouring
cells compare small whole numbers, even them out and write down what they learned. They follow one fixed rule. The
reference rule is the [Unison Spindle law](candidate_laws/unison_spindle/README.md), its control is the
[Unison Loom law](candidate_laws/unison_loom/README.md), and other laws are under investigation. What the sphere
settles on is its history, and every result in this folder is a statement about what named observers on that sphere
record and compare.

We are searching for the law whose observers record exactly what we experience and measure, in the holographic space
that they reconstruct from their records. That law must both produce exactly the measured particle spectrum and meet
all 31 [OpenWave](https://github.com/openwave-labs/openwave) criteria. The final law, the one that unifies the theory
and discharges all premises, has not been found. The search for that law is work in progress. On the reference law
observers reconstruct effective field descriptions of their own records: the electric reports follow the recorded
transfers, and on the two lowest angular bands a driven 2+1D quantum field with a supplied action describes them, where
a classical field fits as well. Observer 0 can continue its incoming reports into a regular field in a ball, a
conditional 3+1D reading. Holographic decoding into three dimensions is work in progress. Among the records of the
reference law we do not detect the measured particle spectrum.

Spindle and Loom differ only in the free turn of each home's five-level hand. Loom turns two of the five levels by one
phase per write. Spindle turns the whole hand with two frequencies, so one recorded sign carries both, and extra whole
turns of a home's clock change its recorded signs. With the fractional turn fixed, the signs of each sphere of 320 homes
reject every faster clock from 1 to 78 extra turns per write. All records that do not involve the hand are byte for
byte the same on both laws. The [law, the difference and the theorem chain](candidate_laws/README.md) state at each
step which premise the law must supply, what Spindle's records show and its status.

| Folder | What it holds |
| --- | --- |
| [candidate_laws/](candidate_laws/README.md) | the reference law, [Unison Spindle](candidate_laws/unison_spindle/README.md), its control [Unison Loom](candidate_laws/unison_loom/README.md), and the laws under investigation |
| [executable_model/](executable_model/README.md) | the fixed cell, the spheres of 20, 80 and 320 cells, their rotations, the level 202 census and the replay of the reference law |
| [evaluation/](evaluation/README.md) | the evaluator that checks a law against its assessment and writes its scorecard |
| [cosmology.py](cosmology.py) | the level 202 vacuum values, with the screen read as a late observer's horizon |

## Executable model authors

Bernhard Mueller, Mario Poneder, Jinwook Kim, Daniel Ari Friedman, Brieuc de La Fournière and Stig Norland.
[An Executable Observer](../paper/executable_observer_construction.pdf)

[Stig Norland’s audit](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/docs/OPH-AUDIT.md)
asks what a reduced record can miss. On the smallest Spindle sphere the
[full transactions](candidate_laws/unison_spindle/conditional_entropy/OPENING.md) locate a change
that leaves every parity and reversal unchanged. Across two groups of
[repeated messages](candidate_laws/unison_spindle/registration/PERIOD.md#can-the-reader-reverse-the-sign),
the two readers sometimes disagree about which detector recorded the longer interval.

## Run it

```sh
pip install -r requirements.txt
python -m model                          # settle the eight stored Spindle runs again and compare them with the records
python -m model --full                   # the eight fresh runs of the confirmation cohort as well
python -m model carrier                  # the checks of the fixed carrier
python -m model cosmology                # the level 202 vacuum values
python -m pytest -q model/candidate_laws/unison_spindle   # the tests of the reference law and its readings
python -m pytest -q model                # every test
```

`python -m model` compares the integer history in `home.json` byte for byte and the receipts of home 0 and the last
home. The floating-point arrays depend on the linear algebra library, and `--arrays` compares them as well; they match
byte for byte on macOS with Accelerate. [How to get the runs](../docs/research/LSS202_DATA.md)

## The level 202 sphere

The hypothesis is that our Universe runs on the sphere of 20 × 4²⁰² cells. The area of one cell is fixed by the
electromagnetic coupling, and the screen is read as a late observer's horizon, which is a premise. The screen area
A ≈ 3.52057 × 10⁵³ m² then fixes the vacuum term Λ = 12π/A ≈ 1.070823 × 10⁻⁵² m⁻² in that observer's effective
description and a vacuum rate of 55.26745 km/s/Mpc. With the measured matter share 0.3153 the present rate is
66.7912 km/s/Mpc. The neighbouring levels 201 and 203 double or halve the vacuum rate, so a rough measurement picks the
level and sharper ones test the value. Compared with the joint ΛCDM fit to the microwave sky and galaxy distances, the
predicted vacuum density lies 4.28 standard deviations low. No record of the reference law reaches Level 202, and a
slice of it is in preparation. [Calculation](cosmology.py) ·
[Paper](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf)

## Clocks and what is supplied

No result here uses a global clock. Each clock is a named observer's own count of its records, and a duration needs that
observer's calibrated clock. A home's version count is its own clock, and Spindle assigns no SI second or cosmic epoch.
On the reference law the makers supply the five-level hand with its opening state and its detector, the port axis and
the two rates of the free turn, the instrument precision, the charge direction, the action of the field with its
opening links and zero opening field, the colouring of the ports, the full enrolment of the homes, the bound on the
stop word and the reference of the modular clock. Readers add charts, clock conversions, areas and angular
conventions, and each is named where it is used. One Planck time per active write is a convention of units that no
Spindle file uses. The [Spindle page](candidate_laws/unison_spindle/README.md) names the open link of every reading.
