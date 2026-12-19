# Where does the field calculation put the extra work?

The [meter bound](POWER.md) leaves part of the difference
outside the final central electric energy. In one calibrated
field description, the largest contributions are **other
electric components and the loop potential**. The amounts
depend on the numerical continuation. The original
instruments leave both terms unresolved at the terminal cut.
[New measurements on replicas](../fringe/README.md) resolve
both with extra apparatus and test the forecasts below.

[Plan](SPLIT.md) · [Reader](split.py) · [All trials](split.json)
· [Checks](test_split.py) · [Energy identity](../exchange/README.md)

## 1 · Same deliveries and a numerical control

Use [the two neutral branches](README.md) at receivers 0 and
79. Use the loop reports only to check the prediction. Supply
the same initial zero electric reading, calibrated ports and
action. Compute from the first opening differences and **all**
recorded transfers, ordered by active labels as in the repair.
One reference modular increment is $\pi/(6\log 3)$ per origin
write. Each branch runs through its own last close.

The first calculation uses the law's link implementation.
The second uses the separate loop derivative and exponential
in the [reader](../../unison_loom/reader.py). Repeat the
second after moving every initial contrast by one floating
point spacing away from zero. This tests sensitivity with
the reported currents held fixed. Neither numerical control
is another settled history.

Mark the first difference above $10^{-7}$ against the first
calculation in kinetic energy, its two components, potential,
modified energy, its correction, or the single-step and
accumulated work and remainder. Each alternative crosses the limit on ten of the
32 histories. The first crossing for the second calculation
is on write 73 of L1-840048 A. The largest discrepancies
are 5.22 and 4.66 action units. Keep all histories. The
three continuations give examples of sensitivity, with no
guarantee that they bound the numerical error.

## 2a · A conditional balance and a separate detector

Use the [action identity](../../unison_loom/ACTION.md#work-and-stability).
In each history the change of modified energy equals the
midpoint work plus the sum of the trapezoidal remainders.
The initial terms cancel between matched histories. Take
the branch with more transfers minus the other, then average
over the sixteen preparations.

| Contribution | Law arithmetic | Separate reader | Shifted input |
|---|---:|---:|---:|
| Central electric energy | −0.125 | −0.015 | −0.026 |
| Other electric energy | 2.754 | 2.866 | 2.884 |
| Potential | 1.960 | 1.864 | 1.814 |
| Correction to kinetic plus potential | −0.010 | −0.092 | −0.020 |
| Minus accumulated remainder | −0.270 | −0.226 | −0.250 |
| **Total midpoint work** | **4.309** | **4.396** | **4.403** |

The measured midpoint work contrast is 4.86 ± 0.61. The
combined terminal central energy contrast has simultaneous
limits −1.64 to 3.37. These readings allow all three forecasts.

Use the two **real** loop channels at every corner as a
separate instrument. The work and terminal tests use the
imaginary channels. A corner with degree $m_i$ has weight
$a_i=6/m_i$. The potential estimate is the sum of
$a_i[1-(R_{i,0}+R_{i,2})/5]$ with variance
$6\sum_i a_i^2/25$. The errors do not select transfers,
stopping, arms or forecasts. Use the common first reading
once per pair. For 2,356 readings, squared residuals divided
by variance sum to 2,364.47, 2,377.11 and 2,380.50 respectively.
The two-sided probabilities are 0.894, 0.752 and 0.715.

The last loop report precedes the final update. The **preceding
cut** gives 2.95 ± 1.19 on the meter, against predictions 2.35,
2.32 and 2.24. There is no later loop observation of the final
potential in these deliveries.

A further directional comparison uses the difference of the
two residual sums divided by twice the distance between the
forecasts in detector errors. It has unit variance under the
Gaussian calibration. The original arithmetic is favoured by
1.78 and 2.10 errors from the respective decision boundaries.
That precision is insufficient to select a unique continuation.

## 2b · What this means for the source

Under the midpoint identity and the [joint meter bound](POWER.md),
the mean difference in other kinetic energy plus potential
plus the correction minus the accumulated remainder is at
least **0.9171** in action units on the stated confidence event.
The starting modified energy and final Gauss contribution
cancel within each pair. This bounds the combination only.
Transfer first has an additional cross term.

An account that includes the rest of the field can accommodate
the measured excess. The integration remainder is part of a
numerical balance. It cannot be counted as an emitted particle.
The calculation uses all transfers as inputs. It cannot say
which physical source supplied the work or why one charge took
a particular path. To test energy after disappearance directly,
a receiver needs an independently calibrated final probe of
the potential and the other electric components.
