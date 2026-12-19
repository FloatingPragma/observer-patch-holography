# Do the same trajectories account for another observation?

**Both moving populations have a resolved signed electric response
on L3-1553001 and on the six L2 starts together.** This uses the
[exact 268 release paths](README.md) and a separate instrument in
the same deliveries. A charge-independent signal of equal strength
for a vacancy and a double has the wrong sign for this channel.

[Plan](CURRENT_PLAN.md) · [Measurement](meter.py) · [Independent
projection](meter_check.py) · [All results](meter.json) ·
[Other hands](CROSS.md) · [Fresh test](PHASE.md)

## 1 · Name the current before inspecting the average

For each live vacancy or double selected by the earlier test take
only its moves before cancellation, including any such moves in the
last write. Assign each its **signed** gain at the lower endpoint.
The two columns contain these gains for vacancies and doubles
respectively. Put all other gains, including cancellation, in a
third column. Each transfer contributes once. The signed divergence
of each column accumulates changes of load. The independent reader
uses only origin and current location, fixing the last position at
the cancellation site, even if the final sign occurs elsewhere.

## 2a · Predict a different meter

Use the opening average at the next write on each seam, for
every close with a following opening in the window. The sign test
used differences. In the [specified instrument](../radial/README.md)
the average errors have variance three. Their joint distribution
is unchanged on conditioning on the initial preparation, contrast
draws, closing errors, hand draws, settlement and selected tracks.
The law ranks from a separate closing reading. This distinction
is essential.

Let $D$ have plus at the lower home and minus at the other,
$P=D^\top(DD^\top)^+D$. Loop circulations have zero divergence.
The update therefore predicts that the projection of the mean
of the next opening equals $P$ applied to the cumulative gains.
This identity follows from the law. Its agreement with the
recorded meters and their calibration is the experiment.

Apply $P$ to each cumulative column and the independent meter
vector. Remove the temporal mean of each edge within each start,
allowing arbitrary static offsets. Stack observations within each
panel. In the retained subspace the noise is isotropic with
variance three. For design $X$ and readings $y$ the gain and
covariance are

$$
 \hat g=(X^\top X)^{-1}X^\top y,\qquad
 V=3(X^\top X)^{-1}.
$$

A reduced Laplacian solve and an independent spectral projection
agree on the normal equations to within $3\times10^{-11}$ in
absolute value. [Controls](test_meter.py) remove a unit of
vacancy response in the averages alone, verify the change in
that gain alone and reject a duplicated transfer.

Each uncertainty below is **one** conditional standard error.
The sum uses the full covariance. It would be zero for equal
response to both **unsigned** displacements because the vacancy
column already contains a minus sign.

| Panel | Vacancy | Double | Other | Sum of moving gains |
|---|---:|---:|---:|---:|
| L3, 56 and 59 tracks | 1.028 ± 0.100 | 0.914 ± 0.098 | 0.966 ± 0.064 | 1.942 ± 0.146 |
| L2, 74 and 79 | 0.960 ± 0.079 | 0.910 ± 0.079 | 0.961 ± 0.047 | 1.870 ± 0.115 |
| L3, no like meetings | 1.103 ± 0.197 | 0.808 ± 0.156 | 0.976 ± 0.054 | 1.911 ± 0.257 |
| L2, no like meetings | 0.908 ± 0.138 | 0.992 ± 0.164 | 0.952 ± 0.040 | 1.900 ± 0.218 |

The primary moving responses include one and exclude zero at five
standard errors. So do the descriptive subsets. The unit model
gives $\chi^2=25827.71$ on 25,580 degrees of freedom for L3 and
37470.32 on 37,961 for L2. Their two-sided tails are 0.274 and
0.074. Each start with $n$ homes and $T$ labels supplies
$(n-1)(T-2)$ independent coordinates after projection. The
subsets regroup the same current and give the same unit residual.

## 2b · Limits

Home 0 reads these measurements at seal, and the last home
agrees. A calibrated longitudinal response to signed transfers
does not identify the energy released at a meeting. A universal
coupling to stress could give a separate, charge-even response.
The [energy control](../payment/README.md) and [entropy comparison](../entropy/README.md)
explain the additional measurements that still need a source.
