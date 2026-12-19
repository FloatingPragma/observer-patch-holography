# Is the change in the matched fraction measured?

**2a · Yes with the inside route disclosed, on the pooled L2
contrast readings under the stated model and exchange tests.**
No individual settlement reaches the threshold in this comparison.
The more sensitive [unpaired count](MEASURE.md) is a different
question.

## Prepare a reference inside the same settlement

Use the [same active records](REPLAY.md) and group the retained
pairs by $g$ within one settlement. In the order of origin write
and the fixed matching rule, take adjacent members of each group.
The first is the source and the second the reference. Leave a last
singleton out. This gives 9,320 L2 and 1,610 L3 matched pairs.
Of these, 1,321 and 162 respectively have $g>0$. Keep the
reference distribution unchanged when conditioning the source.
All comparisons take place after the receivers have obtained
the active reports. Pairing by write labels makes no claim
about simultaneous clocks at different homes.

A hold does not couple the two routes. The matched central
alternatives restore their loads before the next block. In one
block the chosen incumbents cannot be one another's neighbours.
Their intervening contacts use distinct edges at the given
write. Each leaves its outside partner's load unchanged.
The two routes and the two sets of probe errors are therefore
independent given the fixed outside transaction context under
the assumptions in [the detector](MEASURE.md).

Let $D_1,D_2$ be the observed numbers of exterior mismatches
on the two members. The observed fraction $Y$ and its mean are

$$
 Y=\frac{4+D_1-D_2}{8},\qquad
 Q=\mathbb E Y=\tfrac12+\frac{c g}{8}(p-p_0).
$$

This follows by counting at the outside contacts. For the
[central one-sided disclosure](match.py) use the conditional
$p$ given that sign. For the [full inside measurement](forecast.py)
use $p=0$ or $1$ according to the observed route. In both
experiments the reference arm stays at $p_0$. The exterior
readout sees neither the central opening nor the inside route.

## What the two verifying homes can check

Here the source observation is the complete inside decision
$X$. Each entry is the mean fraction over the matched pairs
in that class. Errors are conditional standard errors using
the binomial law of $D_1$ and the reference mixture for $D_2$.
For the two-opening contrast $c=1$.

| Level | $g$ | $X$ | Matches | Observed $Y$ | Predicted $Q$ |
|---|---:|---:|---:|---:|---:|
| L2 | 1 | 0 | 277 | 0.3985 ± 0.0077 | 0.4000 |
| L2 | 1 | 1 | 1,007 | 0.5310 ± 0.0049 | 0.5250 |
| L2 | 2 | 0 | 5 | 0.3250 ± 0.0603 | 0.2647 |
| L2 | 2 | 1 | 32 | 0.5000 ± 0.0325 | 0.5147 |
| L3 | 1 | 0 | 32 | 0.3789 ± 0.0227 | 0.4000 |
| L3 | 1 | 1 | 123 | 0.5528 ± 0.0141 | 0.5250 |
| L3 | 2 | 0 | 0 | No observation | 0.2647 |
| L3 | 2 | 1 | 7 | 0.4107 ± 0.0695 | 0.5147 |

The second gap has few comparisons. A formula for its absent
case cannot validate it. With only the sign of the inside setting
disclosed, the two L2 first-gap readings are $0.4887\pm0.0072$
and $0.5108\pm0.0056$, with predictions 0.4795 and 0.5127.
[All sign groups and angular ranks](ball.json)

## Discriminating controls

Set $Z=Y-1/2$ and $\delta=Q-1/2$. In the null, both counts
are drawn independently from the reference at the same gap.
Compute $v=\mathbb E_0 Z^2$ exactly from that finite mixture.
Use the stake $s=\delta/v$. The first score sums
$sZ-\log\mathbb E_0 e^{sZ}$. It uses only the fraction and
the specified assignment, without naming which contact produced
a mismatch.

* **Swap control.** Keep the same stake. If the orientations of
  the measured pair are exchangeable under the null, condition on
  the measured $|Z|$. Replace the log term by $\log\cosh(s|Z|)$.
  This uses no assumed distribution of the magnitudes. It still
  needs conditional exchangeability.
* **Mean only.** For a conditional mean of zero and any distribution
  on $[-1/2,1/2]$, use the smaller log score $4\delta Z-2\delta^2$
  from the bounded exponential inequality. It needs no exchange
  symmetry or known variance.
* **Blank.** Use the average opening with the preceding closing.
  Give it the prediction for the one-sided detector. It should
  carry no response.

| Source is $X$ | Specified null | Swap | Mean only |
|---|---:|---:|---:|
| L2 contrast | 77.40 | 81.05 | 7.83 |
| L3 contrast | 13.69 | 11.76 | 1.37 |
| L2 one-sided | 8.00 | 8.40 | 0.96 |
| L3 one-sided | 2.30 | 2.36 | 0.28 |
| L2 blank | −13.41 | −13.97 | −1.65 |
| L3 blank | −1.20 | −1.02 | −0.15 |

The [expanded exploratory threshold](MATCH_PLAN.md) is 14.06.
The highest specified-null and swap scores in one settlement
are 4.39 and 4.06. With just the sign of the setting disclosed,
the first score on the contrasts is 2.28 at L2 and 2.58 at L3.
The mean-only test never resolves a change in this sample.
[Measured scores](forecast.json) · [Setting disclosure](match.json)

**2b · Application.** The matched statistical ball uses the mean
of the outside fraction. A detected change of this mean under
the stated conditions is evidence for the input to the
[statistical construction](AREA.md). The question family and
choice of reference are supplied. These are retrospective
forecasts in the same selected records. They do not independently
measure the physical area of a ranging sphere.
