# What could 247 know on its own clock?

**At close 70 the same local history at 247 admits two different
arrival probabilities conditional on all stations' readings.**
On a specified equal mixture of eight preparations, 247 can use
its local history and the laboratory calibration to predict
**5/64** for an arrival at its second contact on write 71.

[Renewal plan](LOCAL_PLAN.md) · [Prior versions](local.json)
· [Prediction before enumeration](MIXTURE_PLAN.md)
· [All 64 comparisons](mixture.json) · [Loss proof](Forecast.lean)
· [Same encounter at seal](ARRIVAL.md) · [Replay](REPLAY.md)

## 1 · Change one remote reading

Use the complete L2 pp setting of [the first experiment](README.md).
On the 70th write, renew just the fresh Gaussian error of the
closing measurement on edge 164–244. The [runner](settle.py)
takes a fresh draw for that one error from a separately seeded
generator with the same distribution. The ordinary generator
still advances. All eight interventions run the same law through
consent. We keep the earlier pp as a separate reference.

The [comparison](local.py) verifies every active word, report
and hand answer through 70 in the nine histories. The only
changed entry is that one closing measurement. Replaying the
saved version commitments changes exactly the two endpoint
versions at 70. The [version rule](../../unison/versions.py)
imports the previous prefixes of the neighbours. In particular
247 has the previous version of 244 and its own incident
measurements. Its complete version through 70 is the same.
This equality follows from comparing inputs as well as roots.
The first contact on 71 is also the same quiet comparison
with 246. Neither an opening error nor a simulator seed is
used to identify the remote setting in the forecast at 70.

| Setting | Priority at 164–244 | Arrival probability given the full prefix | Second word at 247 with the original winners |
|---|---:|---:|---:|
| Reference | 0.436 | 1/8 | 52 |
| 1 | 2.717 | 1/8 | 52 |
| 2 | 0.415 | 1/8 | 52 |
| 3 | 1.174 | 1/8 | 52 |
| 4 | 1.756 | 1/8 | 52 |
| 5 | −1.971 | 0 | 40 |
| 6 | −1.016 | 0 | 40 |
| 7 | 1.024 | 1/8 | 52 |
| 8 | −3.078 | 0 | 40 |

All positive settings put 244 between 232 and 167 in the
order at 164. At 244 the encounter with 164 precedes the
one with 247. For every negative setting the latter order
reverses. The [finite arrival argument](ARRIVAL.md) applies.
The same three winning choices are used down the final column.
That column cannot estimate the unconditional arrival frequency.

## 2a · The forecast available at 247

Use settings 1 through 8 with equal probability and keep
the chosen index hidden. This mixture was defined **after**
measuring the eight prefixes. It is a supplied preparation.
The [local forecast](mixture.py) takes just the version identifier
at 247 and the calibration table. It refuses an unregistered
version. All eight settings give the same version, so the
preparation weights stay equal. Before opening 71 the forecast
for word 52 is

$$
 p=(5/8)(1/8)+(3/8)0=5/64 .
$$

The three fresh offers have eight equiprobable orders. We
[specified](MIXTURE_PLAN.md) the five hits before running
the full 64 cases. Each case conditions just those order
bits on 71 following the specified prior history, preserving
the unordered values. All settle after 72 active writes.
Each case reproduces its complete prefix and the same root
at 247. The observed pairs of words at 247 and 244 were

| Pair | Meaning | Count |
|---|---|---:|
| 52, 68 | 247 takes the excess | 5 |
| 50, 70 | 244 retains it | 5 |
| 40, 40 | Both single | 54 |

The five arrivals have bits 011 and indices 1, 2, 3, 4 and
7. This is a complete finite check under the specified
mixture. It does not validate the weights on new random
spheres. The preparer and analyst know the index. Station
247 has no record of it at close 70.

## 2b · The value of the missing record

Use squared probability error for a hit. Any forecast x that
is a function of 247's version alone must be the same in all
64 cases. Its mean error is

$$
 [5(1-x)^2+59x^2]/64=295/4096+(x-5/64)^2 .
$$

An observer given the distinguishing earlier remote report
can separate the two groups. Predicting 1/8 for the first
and 0 for the second gives a mean error of 280/4096.
[Lean verifies](Forecast.lean) a minimum penalty of 15/4096
for missing the report on this design. The proof uses the
measured counts and the supplied ensemble. The receiver
can later check the full conditional prediction when its
delivery is complete. Its own earlier record remains unchanged.

This separation matters for a proposed observer spacetime.
Two observers can ultimately agree about a cause and its
consequence while assigning different probabilities earlier.
A decoder predicting future measurements on a local clock
must respect which prior reports had actually arrived. A
successful retrospective fit alone cannot establish that
stronger prediction.
