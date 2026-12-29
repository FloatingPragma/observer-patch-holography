# Can one observer predict the readings of a hidden clock?

**Yes, in receipt credits.** Observer 1 paid 4 through one door and listened for the next payer. The first 75 answers predicted which payments three other observers would receive later. In a separate experiment on whole spheres, exterior observers predicted three hidden clocks before releasing any of the test grants. Both used Level Indexed Repair v0.1. Independent proper time and the final law remain open.

[Plan and changes of design](PLAN.md) · [Derivation](PROOF.md) · [Clock alternatives](TIMING.md) · [Readings](readings.json) · [Replay](replay.json)

## 2a and 2b · What 1 could tell 4

On bounded Level 202 opening 1505, placement 0, with alternating emitters, observer 1 counted three credits between payments 81 and 82 to 4, then three more before payment 83. How many credits would 4 count between their arrivals?

| Payment | Issue at 1 | Receipt at 4 | Route forecast from the first 75 answers |
|---:|---:|---:|---|
| 81 | 243 | 92 | 1 → 4 → 13 |
| 82 | 246 | 93 | 1 → 4 → 15 → 4 → 1 |
| 83 | 249 | 95 | 1 → 4 → 13 |

The forecast gives **one credit, then two**. Observer 4 received a payment from 15 at credit 94. Each entry has a matching issue or receipt on the same directed contact and ordinal. The table shows dates from the start of this mount. The forecast gives the differences, leaving the origins free.

Emitters 6 and 9 took turns or worked in blocks. Each pulse ran to an exterior receiver before the next launch. After 1 the available branch had two, three or four working relays, beginning at 4. We supplied the cyclic wiring for each possible branch. The [reader](predict.py) saw only 1's book through the receipt answering question 75. It inferred the branch length and a phase describing the future returns. Three and four relays can give **74 identical answers** and differ on answer 75. This counts relays under the stated apparatus. It gives no distance or spatial dimension.

On openings 1505–1508 at placements 0 and 15, every forecast for questions 77–156 matched the withheld routes. The 48 preparations cover 20 distinct combinations of length and phase. The two schedules in each matched pair gave the same phase. These 3,840 paths are repeated deterministic checks. Among successive arrivals from the preceding relay or from 1, **4,918 gaps were one credit and 666 were two**. As a control, one extra input from 13 into 4 broke all eight three-relay forecasts, changing 54 to 56 of the 80 return decisions in each.

## 2a · Which input changed a clock?

In 45 trials on openings 1509 and 1510 the four readers 1, 4, 15 and 30 each recovered a shift from their own early and late return sequences. They counted their own intervening payments. They did not receive the source settings or the intervention dates. The [residue calculation](PROOF.md#a-source-between-two-quiet-windows) predicted all four shifts in every trial.

* One payment into 15 and eight into 47 gave the same first three shifts. Observer 30 distinguished them.
* One into 30 and three into 47 gave the same four shifts (3, 3, 3, 0). Even the complete issue and receipt directions at 1, 4 and 15 agreed for each matched pair. At 30 only the first preparation included a receipt from 51.
* At 9,240 inputs into 47 the four shifts agreed with the blank. This equality concerns the shifts alone.

The dose is a number of admitted payments. Charge, impulse and rest energy require separate measurements.

## 2b · What changes without mounted service?

On each complete sphere at Levels 0–4 we chose a three-station path next to 0 by its wiring. Five distinct working stations bordered it. Ordinary service cleared every release. After 48 separate calibration releases, the exterior readers counted their issues into the path in each of 24 new releases. They inferred the three hidden receipt increments and the returns to 0, keeping every compatible history. The [audit](unmounted.py) compared both ends of all path payments including the ordered payloads.

| Calibration returns available | Increments determined, design | Increments determined, new openings | Returns to 0 determined, new openings |
|---|---:|---:|---:|
| None | 96/720 | 69/720 | 23/240 |
| Only at 0 | 629/720 | 584/720 | 224/240 |
| At 0 and the middle relay's exterior neighbour | 720/720 | 720/720 | 240/240 |

The second witness was chosen on the first ten openings. The further ten changed the path choice, seed and starting stock. Every observed history remained in the predicted set. Some exterior issues can respond to the very traffic under study. The table therefore tests inference within a clearance.

### A forecast made before release

On seed 1515 we allowed a larger panel to give one earlier report each, the door of their last issue through calibration. The [forecaster](before.py) used the same two calibration readers, known wiring and announced grant programme. It closed all 24 predictions **before** the [native run](acquire_future.py) admitted the first joint grant. The three hidden books and all later exterior reports were withheld.

| Domain | Exterior last issues used | Releases wrong if 0 reports the next door instead |
|---|---:|---:|
| Level 0 | 35 | 17/24 |
| Level 1 | 155 | 11/24 |
| Level 2 | 635 | 10/24 |
| Level 3 | 2,547 | 11/24 |
| Level 4 | 7,799 | 22/24 |
| Bounded Level 202 | 4,701 | 21/24 |

All 432 hidden increments and 144 return counts matched. The controls change a report in the calculation. The native books stay fixed. On the bounded patch, for example, the first two grants predicted eight, six and four receipts at 3, 8 and 19 and two returns from 3 to 0. [Earlier exterior reports and later totals](prior-books.json.gz) include the extra reports needed by the control. Every ordinary experiment reproduced with the sender traversal reversed.

The forecast uses a potentially large pool of reports assembled by the experimenter. Delivery of that pool to a single observer would itself need a protocol. The comparisons establish receipt counts with supplied clearances and releases. An [alternative timing assignment](TIMING.md) fits all 96 alternating trials with a common travel time when one relay varies its wait. Inferring a gravitational delay from these counts would require independently distinguishing travel from service and calibrating elapsed time. OPH-09 stays partial and OW-27 conditional.

## A control for a mass experiment

On the separate [two-echo experiment](../../../particle_identification/joint/coast_masses/kicks/README.md), 2035 has identical inquiry words at four doses including an opening-door control. Keeping four distinct earlier histories lets a programmable caller clock imitate either sign of a dose response if the timing windows are wide enough. The [sharp resolution bound](TIMING.md#what-would-the-caller-need-to-imitate-recoil) gives a way to challenge this alternative. The measured integer credits retain their original cyclic response.

## Replay

From the repository root, use Python 3.12 with assertions enabled. The first two commands check the archived books and reports using the standard library. The next three use NumPy and the native C service on Linux. They compare their results with the archives without replacing them.

```sh
law=model/candidate_laws/level_indexed_repair
d=$law/experiments/transverse_survey/reciprocal_beams/return_clocks
python -IBS "$d/audit_returns.py"
python -IBS "$d/kick_precision.py"
python -IB "$d/acquire_clocks.py"
python -IB "$d/acquire_whole.py"
python -IB "$d/acquire_future.py"
python -m pytest -q "$law/test_return_clocks.py"
```

[Mounted books](clock-books.json.gz) · [Whole spheres](whole-books.json.gz) · [Earlier alternating books](../dual-books.json.gz) · [Opening and service](../../../../SPEC.md)
