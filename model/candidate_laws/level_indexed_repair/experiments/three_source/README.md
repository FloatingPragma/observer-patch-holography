# Can observer 0 forecast four released units?

Observer 0 sent sixteen probes, one at a time. The increases on its own receipt clock identified which of **1,944** preparations it was inhabiting. From that record and a calibration made entirely with single releases, it could forecast the counts at all six outlets after a new four-unit release. **All 3,888 forecasts were exact** across two four-unit settings. Using the profile from before the probe train gave 75 correct forecasts. The probes change what the next unit will do. [Collider replay · OW-07 and OW-30](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-source) · [Opening, forecast and controls](PLAN.md)

## What the observers measured

**1 and 2a · Preparation and detector.** Use complete Level 0 spheres, stock 4, placement 1, opening seeds 1879 and 1901, and the ordinary v0.1 service. Run each to clearance. Prepare a bank by funding station 0 with i units (0–161) and station 1 with j units (0–5) and settling again. Across the 972 choices per opening, each set of last paid sides is distinct. One further release at either 0 or 1 permutes the enrolled profiles. The two openings have no enrolled profile in common. Each profile contributes once to every measurement. The native kernel produces the full chronology in both preparation and readout. [Acquisition](acquire.py) · [Native law](../../RULE.md)

For each of the eight subsets of sources 0, 1 and 8, give each selected home one additional unit and allow ordinary service to clear. Each boundary station (32–37) counts its own debits on its collecting side, identified by side and absolute ordinal. Multiple debits at the same door count separately. The experiment uses the laboratory’s admission and clearance boundaries to pool those counts. It assigns no elapsed time to the wait for clearance.

**Two detectors reveal what one detector misses.** Across every one of the eight settings in both censuses the mean counts at **each of the six outlets** add exactly. For example, the total three-source counts on the first bank are (539, 490, 465, 475, 464, 483), summing to 2,916 terminal debits. Now ask two outlets u and v for the product of their counts in each exposure. This counts unordered detected pairs across different doors. At a single door use n(n−1)/2. Compare the three-source total with the sum from the three two-source trials.

| Opening | Outlet pair | Sources 0+1 | Sources 0+8 | Sources 1+8 | Pair-sum forecast | Three sources |
|---|---|---:|---:|---:|---:|---:|
| 1879 | 34 and 35 | 80 | 70 | 73 | **223** | **200** |
| 1901 | 34 and 35 | 73 | 67 | 67 | **207** | **194** |
| 1879 | 32 and 33 | 73 | 85 | 87 | 245 | 226 |
| 1901 | 32 and 33 | 64 | 80 | 78 | 222 | 223 |

The original comparison at 32/33 changed sign. The 34/35 pair, chosen for its largest absolute difference on 1879, gave a deficit on the held 1901 census. The total variation distance between the two complete normalized pair distributions is **83/2,916 (2.85%)** and **175/2,916 (6.00%)**, respectively. This is the discrepancy for an unordered pair drawn uniformly from the three detected pairs of a complete exposure. The finite census has no sampling uncertainty on its stipulated cohort. Both the grand total and the six individual outlet balances close: twice the change in same-door pairs plus all changes in cross-door pairs incident to each outlet equals zero. [All 21 bins and both controls](readings.json) · [Recompute the counts](check.py)

## Which field description the comparison tests

Prepare one excitation in each of three orthogonal source-mode spaces, allowing arbitrary internal states. Under passive one-particle propagation and a fixed number-resolving detector, a factorial coincidence is a two-particle measurement. In the three-source trial its expectation is a sum over the three choices of contributing pair. The third source is traced out in each term. Ordinary Bose or Fermi exchange is already included in that pair's detector effect. If each two-source control prepares its corresponding reduced pair state, the summed controls must reproduce the three-source measurement. Passive loss into unobserved modes and a mixture of common apparatus settings preserve the identity when every trial is counted and source consistency holds conditional on the setting. The Lean lemma verifies the finite trace identity given those hypotheses. [Finite theorem](PairResponse.lean) · [Two-point scattering observables in quantum optics](https://arxiv.org/pdf/1908.08370#page=28)

The measurements therefore exclude that joint account on these ensembles. Under a common pair detector, the observed total variation also lower-bounds the trace distance between the normalized pair state measured in the triple and the normalized sum of the separately prepared pairs. Which assumption changes is a physical question. Correlated preparation, detector memory, or interactions in the medium can all change the forecast while preserving every one-particle mean. The discrepancy determines neither an exchange sign nor a three-body force.

## The successful forecast uses the medium’s measured memory

On each enrolled preparation, record where one unit from 0, 1 or 8 exits. For releases at 0 and 1 record which enrolled last-side profile their local payments leave. Use only those single-source measurements to forecast a pair or a triple. Take the first source’s measured exit, advance to its measured successor profile, and consult the next source there. Place source 8 last since its successor need not be enrolled. Either ordering of 0 and 1 gives the same six final counts. This lookup predicted **all 5,832 two-source and 1,944 three-source occupation patterns**. Consulting all three sources on the unchanged initial profile predicted only 35 of the 1,944 triples. Absolute times and packet identities can differ between orderings. The [terminal-count theorem](../../RULE.md) explains why serially cleared and jointly admitted units give the same counts when the initial sides and total funding match.

For example, after nine preparatory units at 0 on seed 1879, *each solo release* exits at 34. A joint release puts one unit each at 32, 34 and 35. Station 34’s collecting debit is entry 123 at credit 60. Station 35’s is entry 121 at credit 59. The serial 0, 1, 8 experiment pays the same outlets in the order 34, 35, 32. In that control there is only one eligible unit at a time. Source interaction through retained changes suffices even when the released units never meet. [Outlet words and local clocks](books.json) · [Three native serial controls per display case](witness.py)

## How observer 0 reads and then uses that memory

Apply the same diagnostic to every prepared bank. At a marked grant, observer 0 notes its receipt count. The next grant follows clearance. It can read how many credits it gained since the previous mark, including zero. The sixteen increases identify all 1,944 preparations without their seed, preparatory dose, absolute starting clock or neighbours’ hand readings. Fifteen increases leave one pair of preparations tied. The sixteenth gives 3 credits on one and 1 on the other. It matters to the held forecast: for dose (2, 1, 1), outlet 34 then records two payments in the first case and one in the second. Both cases were separately reacquired. [Last-tick controls](books.json) A common sequence of outlet names identifies the preparation after 28 probes. A single yes/no record at outlet 36 requires 57 probes with the exposure boundaries supplied. These lengths apply to the three specified readers and the same repeated grant, within this finite menu. [Native diagnostic train](probes.py) · [Last indistinguishable pairs](probe-readings.json)

This places an operational lower bound on predictive memory. With the same source, appointment rule and detector, an exact deterministic model must distinguish at least 1,944 initial alternatives. A quantum model giving the 1,944 different records with certainty would require pairwise orthogonal supports for those initial alternatives when represented by a single common measurement, hence dimension at least 1,944. This counts the whole apparatus and prepared medium available to that measurement. The dimension of an individual travelling unit is a separate question.

The reserved test prepares the same sixteen-probe diagnostic afresh and passes **only its sixteen integers** to the predictor. Account for the changes caused by the sixteen releases. Before reading either outcome, forecast the six counts from simultaneous source doses (2, 1, 1) and (1, 2, 1) at (0, 1, 8). No four-unit exposure is part of the calibration. On the first displayed bank 0’s diagnostic ends at credit 131. The first dose then pays 33, 34, 35, 36 and the second pays 32, 33, 35, 36. The two doses give different count patterns in 416 of the 1,944 preparations. The full predictions are correct in both settings throughout. The supplied source schedule and admission boundaries are part of this experiment. A common free field, a particle mass, and propagation on an independently ranged metric would each require further measurements. [Blind predictor](held.py) · [First held readings](held-1879.json) · [Second held readings](held-1901.json)

A follow-up removes all sixteen intermediate funding appointments. During a single period-matched pulse, source 0 identifies the preparation from 155 local paid/received bits and forecasts the same four-unit outlet vectors. At the original bulk dose of sixteen, two named observers can recover the response by comparing their own prefixes. [Unmarked diagnostic and transfer controls](../unmarked_observer/README.md)

## Reproduce

Run from this directory with Python, NumPy and the native C compiler used by the candidate. Each command checks the stored results. The census and probe acquisition commands settle or resume the unmodified chronological kernel. The analysis reads only the deposited records. The final two commands regenerate every individually dated display and Collider frame in memory.

```sh
for seed in 1879 1901; do
    python3 -I -B acquire.py --seed "$seed"
    python3 -I -B probes.py --seed "$seed"
    python3 -I -B held.py --seed "$seed"
done
python3 -I -B check.py
python3 -I -B probes.py
python3 -I -B witness.py
python3 -I -B cards.py
```

From the repository’s Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/three_source/PairResponse.lean` for the finite trace identity.

Two uninterrupted calibration releases on these openings predict the counts at two waiting receivers, including the additional work delivered when just one releases its stored units. [Two-gate measurement](../local_service/screening/README.md)

On a separate bounded Level 202 patch, one funded forwarding station can be identified from the counts at 0 and 5. The calibration uses the contact roster measured before either release. [Two-receiver source identification](../local_service/screening/level202/README.md)

Allowing several donors gives an exact imitation of one pair of counts. On the other exposure the counts still give a lower bound on the funding that must have been admitted at station 7. [Multiple-donor controls](../local_service/screening/level202/mixture/README.md)

Observer 11 and observer 10 can also predict the change in work at their own doors when two previously untested donors exchange roles. A one-grant control with the same normalized source balance breaks agreement between the routes. [OW-20 donor exchange](../local_service/screening/neutral_field/README.md)

A separate signed probe leaves the large 180-payment shift at observer 7 unchanged. Observer 11 can detect a smaller interaction that survives subtracting the source alone. [Two-source work comparison](../local_service/screening/neutral_field/probe/README.md)
