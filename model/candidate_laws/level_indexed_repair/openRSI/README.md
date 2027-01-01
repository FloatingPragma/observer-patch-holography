# OpenRSI results on level-indexed repair

**1 January 2027** · [Reference law](../SPEC.md) · [Scorecard](../SCORECARD.md) · [OpenWave comparisons](../openwave/README.md) · [Replay](verify.py)

The latest comparisons ask which date a buyer can recover, how much accuracy two readings cost in one quantum instrument, and how small a detector or a graph can be. The [pause experiment](../openwave/clock_response/pause/README.md) separately tests whether a phase advances without further supply. These are local results for review. No external submission or score is recorded here.

## Results by question

| Public problem | What was established | Scope and outstanding check |
|---|---|---|
| [PC-002182 · Joint energy and event time](https://openrsi.foundation/openrsi-physics/commons/p/PC-002182/) | [Exact finite-delay region](two_dates/REGION.md) for a canonical positive-energy clock. With two equally likely delays the sharp product is about 0.295053 ℏ. A [restricted pointer](two_dates/RECOIL.md) approaches it with an inverse fifth power in mean recoil. | Specific target class. The [fixed purchases](two_dates/README.md) recover 23 versus 24 local contacts on two repair placements. The quantum measurement and physical units are supplied separately. |
| [PC-009505 · Qubit measurements](https://openrsi.foundation/openrsi-physics/commons/p/PC-009505/) | [A rational construction](measurement/README.md) realizes any finite compatibility family with at most order 2ⁿ/n outcomes per label, including error tolerances. | Existence was known. The bound concerns the number of outcomes. H supplies two test designs. A physical qubit detector realizing these effects on the law remains open. |
| [OpenPhysics-Bench 10 · Six-party cuts](https://openrsi.foundation/openrsi-physics/tasks/rep-p3-holographic-6party-v2/) | [Minimum internal vertex counts](rays/README.md) of 6, 7, 5, 8, 5 and 6 for rays 110, 145, 146, 168, 180 and 181. | The benchmark scores edges. The witnesses come from Titov. All terminal choices on the tested Level 0 payment graph fail these six targets. |
| [OpenPhysics-Bench 14 · Seven-party holographic entropy cone](https://openrsi.foundation/openrsi-physics/tasks/hec-7party/) | [17 facet proofs](cuts/README.md) with [integer inequalities](cuts/INEQUALITIES.md), contraction maps and 126 independent tight examples apiece. Two algorithms agree on all the selected examples. | One mathematical problem, 17 distinct answers. All differ under the full symmetry group from the [103 public inputs](https://github.com/farzadjafarihonar/HEC7-Facets/blob/99dbfcea984da10591f87a36e4c5f63efd095852/comparison/inputs.csv). Comparison with the official frozen list remains unverified. No physical entropy unit is inferred. |
| [PC-001823 · Markov assumption in return tests](https://openrsi.foundation/openrsi-physics/commons/p/PC-001823/) | [Operational answer](memory/README.md) with exact worst-case bounds and a necessary and sufficient criterion for finite controls. At both placements P sees half return after three contacts. At six contacts two preparations give one quarter and zero. Earlier measurements distinguish them. | The proof covers the specified lag and population, including arbitrary hidden memory. The apparatus must establish how the earlier readings constrain the uninterrupted return. An unrestricted black box need not allow this. |
| [PC-003957 · Clock observables in linearized gravity](https://openrsi.foundation/openrsi-physics/commons/p/PC-003957/) | [Quantum radar calculation](clock/RADAR.md) for a coherent stationary source, including the joint probability, changes of slicing and the classical limit. Separately, [H's 85 comparisons](clock/README.md) retain both endpoints in every order consistent with the recorded events. | Proposed benchmark solution in the heavy-source test limit. The effective calculation supplies gravity and a quantum optical instrument. Only the event comparison has been established on the repair law. |
| [PC-001069 · Changing internal clocks](https://openrsi.foundation/openrsi-physics/commons/p/PC-001069/) | [Local dates on two observers](../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/disturbed/offset/README.md) distinguish the date of a return from the cost and duration of a trip. | A finite prerequisite. Changing quantum clocks in a closed gravitational system, including turning points and consistency on overlaps, remains open. |

## What changes for calibration?

* **Which histories to compare.** Pooled single-lag returns and even pooled precursor frequencies can agree when the second return changes. The [block-resolved controls](memory/experiment.md) decide the squared-return inference on these preparations. They do not certify Markov dynamics at other lags.
* **Which interval to compare.** In 40 paired reports a change of command shifts both dates on H by one. Reusing the old start gives four contacts in place of three. A position in a global ordering also fails on all 85 reports. Only the observer's dates enter the elapsed count.
* **What drives the phase.** In the [OW-03 experiment](../openwave/clock_response/README.md) the S and X stations need further deposits. Six switches in the measured reply interval also exclude a particular [closed predictor at one rest period](../openwave/clock_response/ENERGY.md). On [32 follow-ups](../openwave/clock_response/pause/README.md) P distinguishes eight responses. None changes during the funded pauses. A [second readout](../openwave/clock_response/pause/repeat/README.md) costs at most six branch grants to identify and restore the response, compared with eight for a fixed sequence. An independently measured rest energy and an undriven phase remain open.

The entropy proofs do not remove a clock or area ambiguity. The next clock test needs a second way to read phase between deposits. Whole cycles between observations and a phase invisible to the existing probe still fit.

[Strong CP](https://openrsi.foundation/openrsi-physics/commons/p/PC-000002/) and [quantum gravity](https://openrsi.foundation/openrsi-physics/commons/p/PC-000004/) remain long-term questions. The smaller results transfer only where the named records discharge the premises of the larger argument.

## Verify the results

From this directory, with Python 3.11 or later, NumPy, a C compiler and a C++17 compiler, run

```sh
python3 -B verify.py
```

The command reacquires the Level 0 books in both orders, checks both graph studies, runs an independent flow calculation on the expanded facets, checks the qubit construction and oscillator enclosure and reads the bounded Level 202 archives for the return, clock and OpenWave comparisons. It needs no network access. Pass `--offline` to use the archived Level 0 books too, `--prior /path/to/inputs.csv` to check the public reference file, or `--export NEW_DIRECTORY` to keep the expanded graph and map files. Each study also has its own smaller replay.
