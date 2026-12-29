# Reference calculations and assumptions

[Executable model](README.md) · [Repair laws](candidate_laws/README.md)

## Reading an audit

[Stig Norland’s audit](https://github.com/StigNorland/OPH-investigations/blob/1b4acede33b34527b2a3ab08bbf78f1b4af7749d/docs/OPH-AUDIT.md)
asks what a reduced record can miss. Its tests ran on an earlier law, which the [archive](archived_laws/README.md) keeps.
On the archived Janus law the [signed pages](archived_laws/janus/DIRECT.md) keep both reported signs, because the
final directions alone lose facts.

## Replay precision

`python -m model` replays level-indexed repair on the complete Level 0 and Level 1 spheres.
It compares every native buffer with the [released records](candidate_laws/level_indexed_repair/fixtures/README.md),
including Ada’s and Bea’s clocks, and matches the labels in order at both ends of every working contact.
Use `python -m model --all` to check the history fingerprints of all eleven ordinary runs.

`python -m model.archived_laws.janus.replay` replays the four [runs of the archived Janus law](archived_laws/janus/records/results.json)
in exact integer and sign arithmetic and compares every book, clock and received seal.

## The level 202 sphere

The hypothesis is that our Universe runs on the sphere of 20 × 4²⁰² cells. The area of one cell is fixed by the
electromagnetic coupling, and the screen is read as a late observer's horizon, which is a premise. The screen area
A ≈ 3.52057 × 10⁵³ m² then fixes the vacuum term Λ = 12π/A ≈ 1.070823 × 10⁻⁵² m⁻² in that observer's effective
description and a vacuum rate of 55.26745 km/s/Mpc. With the measured matter share 0.3153 the present rate is
66.7912 km/s/Mpc. The neighbouring levels 201 and 203 double or halve the vacuum rate, so a rough measurement picks the
level and sharper ones test the value. Compared with the joint ΛCDM fit to the microwave sky and galaxy distances, the
predicted vacuum density lies 4.28 standard deviations low. The level-indexed repair release covers only a
[bounded region at Level 202](candidate_laws/level_indexed_repair/fixtures/README.md). [Calculation](cosmology.py) ·
[Paper](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf)

## Clocks and what is supplied

No result here uses a global clock. Each clock is a named observer's own count of its records, and a duration needs that
observer's calibrated clock. In [level-indexed repair](candidate_laws/level_indexed_repair/RULE.md), Ada and Bea
count their own receipts. The opening supplies the stocks, source positions, starting hands and local priorities.
The [scorecard](candidate_laws/level_indexed_repair/SCORECARD.md) identifies the open premises.

In the archived Janus law a home's version count is its own clock. Neither law assigns an SI second or a cosmic epoch.
For Janus the makers supply the screen of 20 or 80 homes with its twelve directions and charts, the
two-column actuator of the twelve-direction response, the weighting of the private reference draw, the random streams
of the opening, the requests and the reference draws, and the hand of the modular clock, which changes no reply.
Readers add charts, clock conversions, areas and angular conventions, and each is named where it is used. The
[rule](archived_laws/janus/SPEC.md) and the [scorecard](archived_laws/janus/SCORECARD.md) name the open link of every reading.
