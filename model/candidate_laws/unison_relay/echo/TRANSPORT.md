# Where did the returned vacancy go?

**1 · 2a · 2b.** After the controlled fourth comparison, remove the
offer controls. In 64 fresh L0 settlements, the vacancy at 13 or 1
moved unambiguously at least once in **56**. For **212** such movements,
an electric estimate made with the endpoints' own meter and loop
readings gave a current coefficient of **1.093**. The unit-current
prediction passed both comparisons fixed before the repeat. This
connects free movement of a recorded load difference to a later field
reading. The unit coupling is specified in Relay. The test leaves the
source of its work open.

[Contact matching](paths.py) · [Initial paths](paths.json) · [Meter reader](current.py)
· [Initial scores](current.json) · [Repeat plan](CURRENT_PLAN.md)
· [Executions](repeat.py) · [Packets](repeat.npz) · [Seals](repeat_receipts.json)
· [Results](repeat.json)

## What the observers can agree on

At release one vacancy is at 19. The other, called the source here,
is at 13 for the earlier plus at 5, at 1 for minus. Follow each through
the three contacts on every active origin write using the partner
order in the packets. Two neighboring orders agree on the same contact.
On a comparison with exactly one vacancy in and one out, that is the
unique local match. A vacancy meeting a double disappears. If two
vacancies meet, allow both correspondences. Each outgoing vacancy can
then have either origin. This is an ambiguity of the load records.
The hand or other readings might supply an additional distinction.

No identity is assigned to a final vacancy by proximity. The reader
propagates the sets of possibilities and reproduces them in reverse
ready-pair order. The order of disjoint comparisons cannot affect
these sets since they operate on separate homes. The sole final vacancy
on each of these L0 runs has the following possible origins.

| Panel | Source only | 19 only | Both possible | Source uniquely identified at a different home |
|---|---:|---:|---:|---:|
| Immediate release, first 32 | 10 | 13 | 9 | 10 |
| Release after hold, 32 | 15 | 6 | 11 | 14 |
| Immediate release, fresh 64 | 18 | 20 | 26 | 16 |

The released motion includes all ordinary subsequent comparison
offers. The preparation, detector at 5 and fourth appointment still
matter. These counts cannot establish a decay law or free propagation
over macroscopic distances.

## Do the electric readings follow that motion?

Count every actual change of address before the first loss of source
identity. Use the arriving pair and its contact report to predict the
signed electric increment on that edge. Do not select on later survival.
Every endpoint has its opening pair, closing meter and both corner
reports. Use the receiver's delivered copies to combine the comparisons.
Detector signs, simulation state, seeds and fitted distances are absent
from this score.

For a transfer $f$ to the lower endpoint, let $m$ be the midpoint of
the opening offers and $c$ the closing reading. Let $L_3,L_2$ be the
measured complex loop traces on the two blocks at each corner. Use
the [central projection](../../unison_loom/balance.py) of the
[registered action](../../unison_loom/ACTION.md). With $C$ the oriented
edge by corner matrix and five links per L0 loop, the correction is

$$
 z=(2\,\Im L_3-3\,\Im L_2)/5,\qquad B=(2/5)C,\qquad y=c-m+Bz .
$$

The factor $2/5$ is the step $1/3$ times the loop weight $6/5$.
The central projection removes the common trace. Opposite loop
traversals contribute opposite signs. The term $Bz$ therefore cancels
the magnetic kick in the conditional mean. At each write the choices
depend on earlier measurements and the current opening contrasts. The
midpoints are independent of the contrasts in the stipulated Gaussian
instrument. New loop and closing errors are independent of the
comparison choices. On the selected edges the error covariance is the
corresponding submatrix of

$$
 V=6I+(39/25)BB^T .
$$

Use $S=\sum f^TV^{-1}y$ and $I_f=\sum f^TV^{-1}f$ over writes,
keeping correlations of simultaneous readings. The fitted coefficient is
$S/I_f$. The conditional Gaussian log score of unit gain relative to
gain $a$ is $(1-a)S-(1-a^2)I_f/2$. This compares successive meter
predictions given the contemporaneous load comparisons. It does not
assign probabilities to how the whole paths would change under a new
repair law.

| Panel | Identified movements | Fitted coefficient | Log score of unit vs zero | Unit vs reversed |
|---|---:|---:|---:|---:|
| Immediate, initial | 163 | 1.801 | 31.50 | 87.21 |
| After hold | 153 | 0.836 | 7.60 | 37.83 |
| Immediate, repeat | 212 | 1.093 | 18.84 | 69.46 |

The first estimate was unusually high. The [input audit](test_echo.py)
checks separately that the simulated instrument errors account for the
deviation in each history. The reader never subtracts these errors.
The repeat used indices 32–95 inclusive with fresh signs and unsorted
free offers after write 4. Unit gain also beat the earlier 1.8 rival by
**7.82** log units. Both planned comparisons cleared $\log 100$.
These are independent continuations of one prepared encounter.

The association at a fixed home can disappear while a moving load
still produces a signed field response. The next physical question
is whether the same identified movement debits a separately measured
energy account or changes another observer's recoil. Treating the
field increment itself as that payment would make the comparison
circular.
