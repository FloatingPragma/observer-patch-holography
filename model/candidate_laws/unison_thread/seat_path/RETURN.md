# Does a previous move suppress the next return?

**The fitted preference does not carry across the time split.**
On L3-1963001 it favours fewer returns in training. In the
later records, 50 signed deviations return against 35.33
predicted without the preference. On L3-1973001 there are
22 returns against 27.43. Repeating the comparison with the
observed closing order leaves both conclusions unchanged.

[Plan](RETURN_PLAN.md) · [Forecast](returns.py) · [Results](returns.json)
· [Independent checks](test_returns.py)

## 1 · Which earlier home?

In each [settled Thread history](README.md), receiver 0 compares
the agreed reports of two successive active intervals. The
modular reference at each origin advances by $\pi/(6\ln3)$
per interval. At close t take every eligible launch A. Trace
its deviation through the previous write to the home B that
had it at close t−1. Both ends of a changed odd comparison
identify the direction of the transfer. A meeting with a like
load loses the individual name. A return requires a different
earlier home and a [certified endpoint](README.md) B on t+1.

Keep each arrival through any number of previous transfers if
B is unambiguous and differs from A. The strict selection also
requires certification of that entire previous interval by
the forward rule. Both selections precede the later outcome.
Keep a second interval censored by a possible encounter as
no certified return. An inaccessible B counts as a trial with
probability zero. Counts below are for the primary selection.

| Start | Ambiguous before launch | Unchanged home | Training trials | Later trials | Later censored | Later returns |
|---|---:|---:|---:|---:|---:|---:|
| 1962001 | 0 | 16 | 58 | 97 | 2 | 9 |
| 1962002 | 1 | 31 | 94 | 92 | 11 | 5 |
| 1962003 | 0 | 19 | 67 | 100 | 8 | 5 |
| 1963001 | 3 | 65 | 214 | 349 | 28 | 50 |
| 1973001 | 0 | 70 | 251 | 281 | 19 | 22 |

## 2a · What would the observer predict?

Let p be the endpoint prediction for B under each candidate.
Test an extra tendency to avoid B by multiplying the predicted
odds by w between 1/8 and one. Fit w on launches t = 2–32
separately for each history, selection and forecast. Score
it on t from 33 through the original cutoff. The last training
outcome is at close 33. The first held outcome is at close 34.
These histories were previously studied. Only the fit has
a time holdout.

On labels with return indicators Y the log gain is

$$
 \sum_t Y_t\log w-\sum_t\log(1-p_t+w p_t)
$$

with a term for every eligible launch. The fitted value makes
the predicted training count match the measured count when
possible, otherwise it is an endpoint of the interval.

The joint prediction uses the same signed means as the
[one-interval test](README.md). To hold steering fixed, reveal
the actual closing values at t and use their ranks and
threshold split. All deciding offers for t+1 remain hidden.
This leaves just the fair transfer forecast at the observed
order. The other two controls use additive means and zero
means with the same Gaussian precision and threshold.

| Start | Joint expected returns, later | Fitted w | Later gain | Order fixed expected returns | Order fixed w | Later gain at fixed order |
|---|---:|---:|---:|---:|---:|---:|
| 1962001 | 10.12 | 1 | 0 | 9.04 | 1 | 0 |
| 1962002 | 10.35 | 0.466 | 1.94 | 9.86 | 0.394 | 1.73 |
| 1962003 | 9.44 | 1 | 0 | 9.07 | 1 | 0 |
| 1963001 | 35.33 | 0.773 | −4.71 | 38.07 | 0.814 | −3.06 |
| 1973001 | 27.43 | 0.769 | 0.66 | 25.14 | 0.869 | 0.24 |

No fitted gain reaches the descriptive threshold
$\log(20000)=9.90$ in either direction under any prediction
or either selection. On the larger starts, requiring previous
certification reduces later trials to 196 and 127. With
the joint means the gains then fall at 0 and −0.18, and
at fixed order they are 0 and −0.14.

For a **fixed** halving of the odds the later joint gains
are −16.32 and −1.02 on these two starts. At fixed order
they are −14.42 and −2.12. This strong preference loses on
the first of those histories in the primary selection. The
strict selection gives −10.28 and −1.97 for the joint forecast
and −8.97 and −2.21 for fixed order. Even a halving has
limited resolution. The accumulated expected loss under the
base forecast at the attained later exposures is below 6.4
log units in every comparison, below 2 on the smaller spheres.

## 2b · What is left open?

A return compares named homes. A graph route through several
contacts does not supply a physical velocity or identify
an inertial frame. Field feedback and the measured order can
carry memory of motion. The test checks an additional common
penalty on one exact endpoint. Wider angular persistence,
an independent range and the physical proper time of the
same moving excitation remain open.

~~~sh
p=model.candidate_laws.unison_thread.seat_path
d=model/candidate_laws/unison_thread/seat_path
python -m "$p.returns" | cmp - "$d/returns.json"
python -m pytest -q "$d"
~~~
