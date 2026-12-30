# Two paid probes reveal where a grant was made

Observer 7 paid one unit, recorded its first outgoing door, and paid for the same probe again. Between the two purchases, observer 0, observer 33 or observer 65 could pay one unit. With the same 54 starting settings on each arm, the reading **door 0 followed by door 2** occurred eight times when 0 paid, three times when 33 paid, three times when 65 paid, and never on the blank. The source address was chosen by the experimenter. The detector needed only its two local funding entries and the next issue after each.

| First reading at 7 | Second-door counts (0,1,2), grant at 0 | Grant at 33 or 65 | Blank |
|---|---:|---:|---:|
| Door 0 | (0,4,8) | (0,9,3) | (0,12,0) |
| Door 1 | (8,1,12) | (3,0,18) | (0,0,21) |
| Door 2 | (4,16,1) | (9,12,0) | (12,9,0) |

On setting 0020 of the 1477 ordinary-priority panel, observer 7 first issued on door 0 at credit 0, debit ordinal 1. When 0 funded the middle grant, 7 later issued on door 2 at credit 1, debit ordinal 3, for its second purchase. With the middle grant at 33, it issued on door 1 at credit 0, debit ordinal 2. The blank gave that same pair of local readings. All actual purchases ended in an identified outlet to the collector. Both active comparisons cost exactly three units, two at the detector and one at the selected source. [Continuous funding logs and bilateral words](books.json.gz)

## What the earlier transitions predicted

The 54 recurrent settings were enrolled once each. On this class each one-grant purchase is a permutation, so both dates separately retain their original marginal distributions. The first probe itself changes the setting. Composing that registered probe transition with the selected intervening purchase predicts the second door, conditional on the first and the initial setting. The prediction used only single-step data from the 1477 ordinary-priority opening and was committed before acquiring these sequential records. [Protocol and registration](PLAN.md) · [Numerical predictions](forecasts.json) · [Registration commit](https://github.com/FloatingPragma/observer-patch-holography/commit/2ea4bbcff1)

All **2,592** paired probes matched, including the setting-wise predictions on both Level 2 seeds, both service orders and all three outer detectors. The two dates separately had counts (12,21,21) at 7 and 33 or (21,12,21) at 65 in every arm. The joint count tables at 65 use its own numbered doors. On each detector, the total variation distance between the joint distributions is **8/27** for 0 versus an equally funded other leaf and **25/54** for 0 versus blank. Total variation is the largest change in probability of an event formed from the reported door pair. A repeated door occurs on two of 54 settings when 0 pays and on zero settings in every control. The two equally funded other leaves have identical joint distributions to each other at that detector. [Original recurrent survey](../README.md) · [Independent decoder](read.py)

The source has been changed on otherwise matched runs. A single-date population, the local clock’s conversion to elapsed time, and a gravity prediction are separate questions. The experiment establishes a source-dependent two-date statistic at fixed active budget and fixed enrollment.

Run `python3 -ISB forecast.py` and `python3 -ISB read.py`. In the simulator environment, `python3 -IB acquire.py` repeats every acquisition and checks the compressed archive.
