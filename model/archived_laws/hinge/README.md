# Hinge

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Scorecard](SCORECARD.md) · [Proofs and receipts](PROOFS.md) · [Larger screens](SPHERES.md) · [Settlement and wave](law.py) · [Exact run](run.py) · [Signed check](memory.py) · [Screen](screen.py) · [Tests](test_hinge.py)

**Neighbouring cells of the holographic screen keep one sign on the link between them. Local repair makes the signs around every corner agree, every repair leaves a count, the counts start a reversible wave, and a new question between neighbours is answered by a signed check that keeps or weakens earlier predictions.** Hinge was a research candidate for the repair law. The final law has not been found.

## Status

**Agreement and probability.** With the [marked 20 and 80 cells](MEANING.md), the two authors recover the same signed question after subdivision, even when a different child answers. [Maximum randomness](PROJECTION.md) selects the complete issued probabilities if hiding a reply preserves the mean of a compatible comparison. Agreement of the two authors alone permits a higher-entropy alternative.

**Established on a screen of 20 cells.** Local repair settles every corner from any starting signs. Both cells of a link hold the same record of every sign. The wave is reversible and its readings identify which links were repaired. The signed check gives the probabilities of quantum measurement for the tested questions, including the 9 in 10 agreement of two cells after one weak check. The order of all recorded events fits a chart with three space dimensions and one time dimension.

**Postulated, so it counts as an input.** The signed check is one of the law's four rules, and it is the update rule of a quantum measurement. The quantum probabilities above therefore follow by construction. They confirm the rule and are no evidence that quantum behaviour comes out of repair. In the 20-cell run the check also works on a memory of its own and never touches the signs and packets of the screen. The result OPH needs is the same numbers from two cells that use only their own signs and packets.

**What the cells can recover.** On refined Hinge screens the homes can tell the two corner rules apart from their own averages. Two controlled openings determine every link sign. Across a divided side the flat control carries the same signed comparison on either route. Literal Hinge cancels it in the sum. This tests a scalar on two paths. The [marked page comparison](MEANING.md) uses a specified route and a different reading. [Proof and replays](route_recovery/README.md).

**How far the wave goes.** Opposite repairs can reinforce or cancel. With a chosen set of inputs and receivers the returns give both linear maps of one weak check. Both outputs arrive together. The same reader fails on the next interval. [What can be recovered when the sign is lost](route_recovery/TRANSFER.md).

**Provided by the experiment.** The questions, the private randomness, the joint memory of the checked cells and the order in which corners are repaired (a tree chosen in advance) belong to the test and are no part of the law. The gauge algebra is established for the actuator that delivers the signs, taken from the earlier candidate Fold.

**Open.** Elapsed time, distances, curvature and a source of gravity. A particle that moves after release has not been shown.

**On refined screens.** [Two groups of homes](packet_clock/FIELD.md) read the same interval in paired packet exchanges from spatial spread and phase. A [uniform bound](packet_clock/FIELD_MODES.md) gives exactly twelve positive frequencies above the regular band from Level 2 onward, counting multiplicity. Any combination in that sector retains part of its squared mean profile at the original corners. On a regular patch [a signal spreads](packet_clock/MOTION.md) while its source remains distinguishable. [One receiver](packet_clock/RANGE.md) reads a range in contacts on a prepared line. On Level 6 [six distant stations](packet_clock/ERASURE.md) recover each of four missing launch counts with a shared exterior calibration.

**A wave that stays near a corner.** On the 20,480-cell screen, [three groups of observers](THREE_REGIONS.md) identify the release region on all 256 successive arrivals. Their readings nearly reverse after 16 arrivals and return after 32. An [integer proof](RETENTION.md) guarantees a changing signal near the corner through ten million arrivals. The corner itself can trap a wave. Changing the vote at six-cell corners makes the detector lose the release region on most late comparisons. The original 20-cell rule leaves that vote unspecified. [Larger screens](SPHERES.md) reach 5,242,880 cells.

**Other observer tests.** [Four neighbours recover the opening](PANELS.md) · [The two-frequency clock](PHASE_READOUT.md) · [Count across gaps and recover damaged records](packet_clock/README.md) · [Sharp parity under supplied checks](SIGNED_INSTRUMENT.md) · [Exterior information and entropy](ENTROPY_SECTOR.md) · [A conditional range prediction](RANGES.md)

## The rule

A cell is a triangle of the screen. A link joins two cells. Five or six cells meet at a corner. The code calls them homes, sides and corners.

**1 · Signs and corner votes.** Every link carries one sign. Its two cells read it with opposite sign, like the two ends of an arrow. A corner vote is the product of the signs met on one walk around the corner. The opening gives every link a random sign.

**2 · Repair.** Corners are visited along a tree, from the leaves to the root. A corner whose vote is −1 reverses the sign on the link toward its parent. That repairs the corner and passes any remaining disagreement to the parent. Every corner ends at +1. Each time a sign is written, both cells of the link add one to a count.

**3 · Wave.** The counts start a wave of integers. In every round a cell receives one integer from each neighbour and answers each neighbour with twice the sum of the three minus three times what that neighbour sent, multiplied by the link's sign. The step is reversible, so no information is lost. A cell's reading in a round is the mean of the three integers it received.

**4 · Signed check.** A check asks one question of a cell, or the product of two questions across a link. The memory holds a signed count for every comparison that could be asked later. A reported sign w changes all counts at once: a comparison compatible with the check becomes (k²+1) times itself plus 2kw times its product with the check, and a conflicting one is multiplied by k²−1, where k is 1 or 2 cells. A sharp question (k = 1) repeats with certainty and erases conflicting predictions. A weak check across a link (k = 2) repeats 41 times in 50 and leaves three fifths of a conflicting prediction.

## What the observers record

| Reading | Result on 20 cells |
|---|---|
| Corner votes after repair | all +1, from every one of the 2,048 possible vote patterns, in at most 11 reversals |
| A cell's own count | 3 plus the number of repaired links it touches |
| Wave readings | two frequencies only; four readings of one cell tell whether it touched an odd number of repairs |
| Two cells after one weak check | their answers agree 9 times in 10 (measured 90.03 ± 0.62 %) |
| Second weak check of the same link | opposite report 9 times in 50 |
| Order of all recorded events | fits a 3+1 dimensional chart; dropping one space axis creates false causal links |

The settlement and the wave of this folder reproduce the 20-cell reference run word for word ([record](records/reference_20.json), [test](test_hinge.py)).

## Scope of the signed run

The [20-cell record](records/reference_20.json) and [replay](test_hinge.py) cover the opening, repair and wave. The [four issued histories](issued/README.md) cover the two signed preparations and their controls. The [verifier](issued/verify.py) checks the expanded archive against SHA-256 `b3efb4327560bc85510ca506ca1e7c073740f22f8bcc2d1736d9e0156dc6ff7c`. The [event chart](geometry/causal/README.md) uses the order of the shared writes. The [memory calculation](memory.py) checks probabilities given the update. The refined experiments use the repair and wave alone.

## Run it

```
python -m pytest model/archived_laws/hinge/test_hinge.py -q
python -m model.candidate_laws.hinge.run 5 --rule hinge --rounds 256 --out runs   # settle Level 5 and record the wave
python -m model.candidate_laws.hinge.verify runs/level-05/hinge-321               # check the files a second way
python -m model.candidate_laws.hinge.spectrum 4 --rule hinge --out runs           # analysis: frequencies of the settled screen
```

Level L has 20·4^L cells. `--rule hinge` asks every corner vote to be +1. `--rule flat` asks −1 at six-cell corners and is the labelled control.

**Records and analysis are kept apart.** [run.py](run.py) executes the law as stated: the repair one corner at a time, the wave one cell at a time, in integers of unlimited size. It writes the records and uses no floating-point number. [verify.py](verify.py) computes the same run with different code and compares every stored sign, count and integer. [analysis.py](analysis.py), [spectrum.py](spectrum.py) and [edge.py](edge.py) are floating-point calculations on the settled signs. Their output goes to an `analysis` folder and is no record of an observer.
