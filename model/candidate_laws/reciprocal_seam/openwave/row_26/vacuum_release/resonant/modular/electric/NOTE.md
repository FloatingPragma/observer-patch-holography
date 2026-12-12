# A compatible bit improves the record without changing its entropy slope

**Maximal accessible information does not select the five-letter reader.**
Even [all three outside charge reports and exchange parity](../partition/NOTE.md)
leave information available on the same preparation. The following extra
bit preserves the entropy balance to first order. This tests the choice
of record in OW-26. Whether any of these costs measures proper area
remains open.

[Level 4 calculation](geometry.py) · [Bounds](witness.py) ·
[Predictions](readings.json) · [Controls](test_witness.py)

## An independent comparison

Use the [ten words and reference](../README.md) at one appointment.
Owners 0 and 256 read dressed parity. The other rim owners 512, 768,
1024 report their charges in thirds. Owners 3 and 1024 report the
electric readings on their contacts to 0 with sign reversed, so 0 can
form the outward sum $W=E_{0,3}+E_{0,1024}$. Keep one additional bit
when the three charges indicate a resonant pair. For $(1,-3,1)$ test
$|W-1/2|>5$ and for $(1,0,1)$ test $|W+1|>5$. These are the one-unit
and four-unit exchanges respectively. Otherwise record zero. Keep
both outcomes. This rule never asks for parity before choosing the bit.

The swap $S$ changes only its two stocks and the electric reading on
0–256. Thus both other seam readings commute with $S$ and the outside
charge tests. The endpoint relation $W=Q_0-E_{0,256}$ follows by Gauss.
Reading either term of the difference separately could destroy the
interference. The two outside comparisons avoid that problem.

## How much can be learned?

Consider one setting and messages encoded in the ten-word subspace.
The full outside triple identifies each of six sharp words and each
of two resonant pairs. Within a pair the parity measurement has
eigenvectors the two equal-amplitude signs, with visibility $F_q$
from the [opposite-sign counts](../../readings.json). Every input
therefore acts as a mixture of these ten basis messages for this reader.
A pair transmits $f(F_q)=\log 2-h((1-F_q)/2)$ nats for equiprobable
signs, where $h$ is binary entropy in nats. Each sharp singleton
transmits zero within its group. For disjoint groups of capacities $c_j$,
maximizing $H(p)+\sum p_j c_j$ gives $\log\sum e^{c_j}$ with weights
proportional to $e^{c_j}$. Hence the full capacity is
$\log(6+e^{f(F_1)}+e^{f(F_4)})$, about 2.2826 nats. The five letters
merge quiet words, merge exits and merge pairs. The weaker pair channel
is a mixture of the stronger one's outputs on the two signs. The capacity
is then $\log(2+e^{f(F_1)})$, about 1.3816 nats. These optimized message
priors differ from the reference used for entropy stationarity.

For either pair $i,j$ let $M$ indicate the extra bit. On sharp inputs
the upper tail has probabilities $p,r$, the lower tail $r,p$ by
reflection. Thus the bit probability is $d=p+r$. For sign $t=\pm1$
and parity $s=\pm1$ the joint probability of $s$ and bit one is

$$
 (d+st\,\mathrm{Re}\langle i|MS|j\rangle)/2 .
$$

The diagonal interference terms vanish because the stock words differ.
Apply Cauchy–Schwarz to each tail separately and add. The conditional
visibility magnitude is at most $B=2\sqrt{pr}/d$. The signed visibilities
with the bit known average to $F_q$. Since $f''(v)=1/(1-v^2)\ge1$,
the extra information for equiprobable signs is at least
$d(F_q-B)^2/2$ when $F_q>B$. The old optimum assigns each resonant pair
weight at least 1/10. This already proves a strict improvement for the
larger reader without optimizing it.

## Why this separates the two inputs

The minimum electric means differ in $W$ by $q(1-R)$, where $R$ is the
unit effective resistance of the 0–256 contact. The alternative four-edge
path gives $R\le4/5$. Reflection puts the mean midpoint at half the total
charge of the two endpoints. The [c5 raw electric variance](../../../energy/README.md)
on either word is

$$
 \sigma^2=9\sum_j v_j^2\lambda_j/\omega_j,\qquad
 \omega_j^2=\lambda_j(1-\lambda_j/36).
$$

Here $v_j$ is the contact component of the normalized transverse mode.
The transverse projector gives $\sum v_j^2=1-R$ and the two incident
faces give $\sum \lambda_jv_j^2=1+6/5$. Thus
$6.6\le\sigma^2\le9\sqrt{12}(1-R)$ from $0<\lambda_j\le9$.
The upper-tail Gaussian likelihood ratio is everywhere at least
$\exp(5q(1-R)/\sigma^2)$. Hence $B\le\mathrm{sech}(5q/(18\sqrt{12}))$
and $d$ exceeds the standard normal upper tail at $5/\sqrt{6.6}$.
These bounds and the lower visibility limits imply a gain above
$1.68\times10^{-7}$ nats per setting. The direct chart gives
$R=0.6493342$, $\sigma=2.9281664$ and a stronger lower estimate
of $2.97\times10^{-5}$ nats with the same conservative group weights.

## What the new bit changes at the reference

At the uniform incoherent opening each resonant pair has either parity
with probability one half, independent of its bit. The two sharp words
give equal bit probabilities. Consequently the first variation of extra
conditional entropy for this pair is $h(d)$ times the variation of its
total probability. Summing over rotated settings cancels this term.
Every word belongs to exactly one resonant pair of each exchange magnitude.
The extra bit therefore preserves the same boundary entropy derivative
for all normalized changes. For finite changes the extra information
cost can differ. This supplies no calibration of a boundary in square
length units.

The result is conditional on the specified c5 Gaussian, access to
simultaneous electric thresholds, coherent preparations and the
[registered instrument](../../../../../../SPEC.md). It is an analytic
prediction using the simulated parity banks. No new electric counts
were sampled. The simultaneous 99% interval covers only the earlier
virtual counting noise. The chart replay checks numerical consistency
separately. Release 20261203-electric-seams-v1, Level 4, seed 2026120113,
manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`.

From RER with its scientific Python environment and adjacent Collider run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular.electric
python -B -m "$m.geometry" --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/electric
~~~
