# Reference calculations and assumptions

[Executable model](README.md) · [Repair laws](candidate_laws/README.md)

## Reading an audit

[Stig Norland’s audit](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/docs/OPH-AUDIT.md)
asks what a reduced record can miss. On the smallest Spindle sphere the
[full transactions](candidate_laws/unison_spindle/conditional_entropy/OPENING.md) locate a change
that leaves every parity and reversal unchanged. Across two groups of
[repeated messages](candidate_laws/unison_spindle/registration/PERIOD.md#can-the-reader-reverse-the-sign),
the two readers sometimes disagree about which detector recorded the longer interval.

## Replay precision

`python -m model` compares the integer history in `home.json` byte for byte and the receipts of home 0 and the last
home. The floating-point arrays depend on the linear algebra library, and `--arrays` compares them as well; they match
byte for byte on macOS with Accelerate. [Manifest of the runs](candidate_laws/unison_spindle/manifest.json)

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
