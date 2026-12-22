# Three readings at home 110 and a test at fixed volume

**Home 110 records three independent changes. One is a local
transfer. Two are loop responses.** The volume of their statistical
spread and the area of its two loop components fail a necessary
test for identifying them with the volume and area in the
six-word entropy argument.

[Initial plan](PLAN.md) · [Eight masks](matched.json) ·
[Two-control plan](VOLUME_PLAN.md) · [Exact derivatives](volume.json)
· [Independent comparison](test_volume.py)

## 1 · Which event does 110 see?

Use the oriented gains toward 110 on edges 173,171,470.
The same three instruments report the pair-average openings
on 4 and 5. The openings on 4 are identical across the masks.
Compute the change on 5 relative to mask 0. The [local
equation](ENTROPY.md#2b--how-receiver-0-checks-the-cost)
predicts it using the incident loop reports on 4 and the three
local gains on 4. Repeat using the closing meters on 4 as an
independent instrument. These are paired tests, one active
reference interval apart for the opening comparison. The
eight masks share the other draws.

| Receiver | Raw rank | Rank after local gain subtraction | Largest error dropping the loop | Largest error dropping the gain |
|---|---:|---:|---:|---:|
| 109 | 1 | 1 | 0.0362 | below $10^{-14}$ |
| 110 | 3 | 2 | 0.1011 | 1 |

The complete rule agrees within $10^{-14}$. At 109 only loop
151 contributes a change. At 110 two loops contribute, 30
and 151. Reversing the loop term at 110 gives maximum error
0.2021. The earlier ten [hand phase settings](../seat_joint/PHASE.md)
change none of the loop, closing or following opening readings
in this check. Use the first hand stream at each setting.

## 2a · What varies at fixed opening geometry?

Write a for the incoming 105 load at the last comparison with
107 and J for the gain there. Relative to $(a,J)=(0,0)$
the [measured changes](matched.py) at 110 are

$$
 R=(X,-X-Y,Y)/3 - (0,\mathbf{1}_{J=1},0), \quad
 X=u a,\quad Y=v_+\mathbf{1}_{J=1}+v_-\mathbf{1}_{J=-1}.
$$

The first term is the loop response, the second is the difference
of local gains. On the original background the measured u and
$v_+,v_-$ are 0.303156, 0.096885 and −0.108579. The local
gain is what lifts a planar response to rank three. The third
component has no independent calibration as a radial length.

Let f be the fraction of equal-input outcomes in the [balanced
family](../seat_joint/BALANCE.md). The four points have weights
$(1+f)/4$ for each J=0 point and $(1-f)/4$ for each moved point.
Define A as the product of the two standard deviations on
principal axes after subtracting the gains. Define V as the
product of the three before subtraction. Direct calculation gives

$$
 A^2=u^2(v_+^2+v_-^2)(1-f^2)/864,\qquad
 V=|u v_-|(1-f^2)/144 .
$$

For V the determinant of three displacements from the first
point has magnitude $|u v_-|/9$. Its square times the product
of the four weights gives the covariance determinant.
[Area.lean](Area.lean) checks the area formula and opposite
slopes of A and the allowance $f\ln 2$. Changing only f changes
V too. An independent variation is needed.

## 2b · Two preparations break the proposed relation

Use 104 complete histories on L2-1552002. Keep the eight masks
on the original preparation. Add six changes of the first pair
difference on each of two distant edges, one edge at a time.
[408](CROSS_PLAN.md) reaches 151 on 4 and
[436](VOLUME_PLAN.md) reaches 30. Eleven of twelve panels
match the required histories. The exception is +25% at 408
where some other homes change appointments. The first eligible
backgrounds are −25% on 408 and +25% on 436. Use the
eight actual outcomes from each and the eight originals.

Give the three backgrounds probabilities $1-x-y,x,y$. Within
each, assign $f/4$ to each equal mask and $(1-f)/4$ to each
unequal one. This varies the distribution over complete records
with common instrument errors. It supplies no extra observer
history. Use the actual openings on 5 without separate centring by
background. Subtract actual gains on 4 for the area calculation
and project onto the plane of zero sum. Across all 24 reports
the corrected sums agree to $7\times10^{-16}$. The origin
and response equations stay fixed.

At $(f,x,y)=(1/2,1/3,1/3)$, V is 0.000171435 and A is 0.00129973.
[The reader](volume.py) differentiates covariance determinants
using rational arithmetic on the recorded binary numbers.
The determinant of the derivatives of $(\log V,\log A)$ with
respect to $(x,y)$ is $-6.64370\times10^{-11}$. Its magnitude
divided by the product of column lengths is 0.029686. Both
columns have length above $2.6\times10^{-5}$. For sufficiently
small changes all weights remain positive. The implicit function
theorem therefore gives local curves at fixed volume with the
following tangents. S is the entropy of the six named words.

| Comparisons held fixed | df | dx | dy | d log V | d log A | dS in nats |
|---|---:|---:|---:|---:|---:|---:|
| V and S | 0 | −1 | 0.300465 | 0 | $1.105\times10^{-6}$ | 0 |
| V and A | $-1.6604\times10^{-6}$ | −1 | 0.337284 | 0 | 0 | $1.151\times10^{-6}$ |

An [independent check](test_volume.py) rebuilds the changes
from the loop instruments, uses covariance eigenvalues and
finite differences, and finds a finite displacement at the same
V and f that changes A. The two nonzero derivatives above are
small. They are properties of the weighted recorded outcomes.
There is no detection claim at this precision for independent
noisy histories.

No single area price makes $dS+\eta\,dA=0$ on both tangents.
Adding the background label to the word leaves its entropy slope
unchanged here because the three backgrounds start equiprobable.
Counting all mask bits instead would give zero entropy slope at
uniform weights. The result excludes this choice of readings
at fixed statistical volume. It leaves physical distance, beam
area and the appropriate entropy of a spatial region open.
