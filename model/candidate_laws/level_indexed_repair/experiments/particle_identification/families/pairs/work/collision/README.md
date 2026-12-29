# What do three matched collisions establish about family?

[Complete Levels 3 and 4](LEVELS.md) reproduce all 168 settings. The prepared contact pattern also agrees at every tested depth from 3 through 210.

At the **same** Level 202 receiver, three deposits crossed with three incoming probes give an exactly diagonal response when the outgoing witness asks “did I receive a single source bit?” Changing only the input labels moves the three positive answers to different pairings. Counting the actual outgoing payments at that same witness gives **one on every pairing**. Both incoming transfers are required for that payment. [Registered comparisons](PLAN.md) · [Receiver and witness books](books.json.gz)

**2a · The collision.** In the established [paired releases](../README.md), the source offsets 0, 2 and 4 leave one distinguishing deposit at three different collection wells. All three wells receive the same query. Whichever well holds the deposit pays it along its guide to the common receiver. Three independently funded probe donors are one, two and three contacts away on the other inlet. They all enter through the same last payer. The receiver starts vacant. On receipt 1 it takes the deposit, on receipt 2 it takes the probe, and on issue 1 it pays a fresh witness. With F = 4²⁰², the receiver is 8F+18, the deposit arrives from 8F+29, the probe from 6F+13 and the witness is 8F+23.

| Independent witness reading | Deposit 0 against probes 1, 2, 3 | Deposit 2 | Deposit 4 |
|---|---|---|---|
| One source bit, original marks | 1, 0, 0 | 0, 1, 0 | 0, 0, 1 |
| One source bit, cyclically reassigned probe marks | 0, 0, 1 | 1, 0, 0 | 0, 1, 0 |
| One source bit, all marks erased | 0, 0, 0 | 0, 0, 0 | 0, 0, 0 |
| Actual outgoing payment under each of these settings | 1, 1, 1 | 1, 1, 1 | 1, 1, 1 |

For the first pairing the receiver’s complete book is `0d 0b 09` and the witness reads `0c`. With the same physical probe recoded, the books become `0d 13 19` and `1c`. The two marks have combined in the ordinary report. Erasing both gives `05 03 01` and `04` on all nine pairs. With either input absent there is no outgoing payment. An isolated unit placed directly at each well reproduces every later ticket from collection through the collision. Both receiver priorities and both physical collars give the same tables. The comparison covers 168 settings per collar, including the single-input, blank and direct-unit controls. The original flight contacts were checked against the earlier archive before the collision.

**What a three-family measurement could prove.** Independently tag two beams by electric sign and rest spectrum, and detect an exclusive two-photon final state without reading either beam’s tag. Pure electromagnetic annihilation conserves charged-lepton flavour. Suppose both beams are independent incoherent mixtures of the same N conjugate species. Fix spin and motion, normalize luminosity, control background and calibrate the acceptance so that each species has one common reaction yield. The measured matrix then has the form Y = A diag(s) Bᵀ. Each species contributes at most one to its rank. Per-beam efficiencies may be included in A and B. Three linearly independent rows would require at least three reacting species on that domain. With measurement intervals, if each matched diagonal lower limit exceeds the sum of its two off-diagonal upper limits, every compatible yield matrix is nonsingular. For a nonzero vector in the kernel, the equation at the largest-magnitude component would violate that inequality. A fourth dark species and distinct species of identical mass can still fit. [Flavour conservation and its experimental scope](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-conservation-laws.pdf) · [Photon-pair kinematics on a common mass standard](../../../../joint/pair_line/KINEMATICS.md)

Here the **reported mark** itself compares the two inputs. Its diagonal matrix has rank three even on the direct-unit controls. The independently read **reaction yield** has rank one. This calibration shows how three labelled copies of the same unit can give an apparent family match on every trial.

Run `python3 -IBS read.py` for the independent reader and `python3 -IB acquire.py` with the reference environment to repeat the native experiment on both collars.
