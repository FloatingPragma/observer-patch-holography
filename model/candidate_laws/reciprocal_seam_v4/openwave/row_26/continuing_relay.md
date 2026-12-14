# Fourteen timing comparisons without remounting the relay

**All six echoes and all eight direct probes fit in 40 continuing records on the same five holders.** Each directional echo retains contrast at least 1/384 after any previous recorded outcomes. This permits one clock comparison across all three triples without transferring a clock origin from one mounting to another. It still requires the clocks to run steadily during the probes.

[Simulation](continuing_relay.py) · [Record](continuing_relay.json) · [Controls](test_continuing_relay.py) · [Exact echo bound](live_echo.md) · [Timing implications](SharedRelays.lean)

## 2a · What the five holders record

Use the Level 4 bridges 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [source check](shared_relays.py) verifies priorities 21,24,1,2 and all 243 colour columns through the first two visits. Repeat the [registered release](../../SPEC.md#which-clock-and-which-order), first and third links on A, second and fourth on B. These are simulated follow-ups with supplied colours and a fixed balanced exterior. Equal charges leave the electric phase common. Start with either [shared preparation](overlap_reference.md), then keep the five live through every test.

Each echo starts by replacing the sender's colour with X or a uniform blank. At elapsed two the far holder tests for X, waits one visit and, **only on a hit**, inserts Y or blank at elapsed three. The sender tests for Y at elapsed five even on a miss. Use independent random rays X and Y from the twelve calibrated settings and independent fair insertion bits. The corresponding local test bases are agreed beforehand. Only the insertion choice carries the signal. Score the frequency of a hit **and** final match per original attempt, in the four settings of the two bits. Subtract reply blank from reply tag, then subtract the same contrast on a launch blank.

| Launch | Sender → far holder | Last read | Reference contrast | Uniform contrast |
|---:|---|---:|---:|---:|
| 0 | 291 → 481 | 5 | .029695 | .038862 |
| 7 | 481 → 291 | 12 | .028292 | .028678 |
| 14 | 483 → 290 | 19 | .026055 | .026071 |
| 21 | 290 → 483 | 26 | .026024 | .026026 |
| 28 | 481 → 480 | 33 | .028743 | .028743 |
| 35 | 480 → 481 | 40 | .041485 | .041485 |

Between echoes run direct probes at 5,6,12,13,19,20,26,27 in the directions in the receipt. On each, replace just the sender with a fresh tag or blank and test at the neighbour one record later. A terminal test and the next launch on the same boundary use different holders. Direct match rates are 2/3 versus 1/3 in either direction. Let 33–35 pass undisturbed. Repeat the **whole** schedule to estimate the frequencies. At .0001 absolute error per joint frequency the contrast error is at most .0004.

## Why the earlier measurements cannot hide a later answer

Condition on any prior classical history of positive probability. The five remaining colours may be arbitrarily correlated. The next settings are independent. The [integer effect test](live_echo.md#a-sharp-guarantee-without-a-specified-background) gives direct contrast 1/3, forward contrast at least 1/12 and echo contrast at least 3456/1327104 = 1/384 on this input. Earlier response to each insertion vanishes by contact order. Conditioning on past outcomes and then averaging preserves these bounds. With immediate reply the middle echo admits negative and positive controls, hence also a zero mixture.

For the numerical table the calculation propagates both projective outcomes and both insertion settings with their original weights. On a miss the far holder leaves its colour untouched at reply time. The sender still makes the independent Y comparison. On the miss branch, averaging that last two-outcome test over the twelve rays gives half the incoming distribution plus half its replacement by a uniform colour independent of the rest, by the same second-moment identity as the echo test. A control explicitly sums all twelve tests. The receipt reports the four rates in units of 10⁻¹⁰ with the launch bit indexing rows and reply bit indexing columns, blank first. Reinstalling the initial preparation before each echo would instead give the [fresh-copy rates](live_echo.md#2a--keep-all-four-contacts-active). The last contrast would equal the first.

## 2b · When this removes a timing assumption

In a stationary flat interpretation with equal proper tick units let holder i's successive boundaries have times n+φᵢ. The phases may be unknown. Across this single continuing schedule the interval from i's launch boundary to j's next boundary is 1+φⱼ−φᵢ, and the reverse interval is 1+φᵢ−φⱼ even on a later visit. Their sum is two. Thus the shared-edge premise of [the timing bound](SharedRelays.lean) follows without comparing phases across separately mounted triples. Ensemble use still requires the same calibration or the timing hypotheses on each history.

The records establish appointment counts and statistical dependence. They do not measure an arrival fraction, a physical delay budget or an invariant gravitational source during intervention. The one-visit wait counts toward any proposed bound on excess delay. The undisturbed regional entropy and action identities alone do not establish them for this sequence. Physical use also requires causal forwarding, matched travel paths, stable proper ticks through measurements and the same source and support calibration. No absolute strength follows from these records alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.continuing_relay"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_continuing_relay"
~~~
