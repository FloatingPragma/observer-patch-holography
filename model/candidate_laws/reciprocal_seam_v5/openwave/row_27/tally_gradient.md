# A signed difference from two neighbouring programmes

**2a · Ordered AC follow-up.** Use v5 World fork 204, Level 202
`20261216-v5-r13952-02`, shot 0. A and C are 1600534730 and 1600534731
on the [registered path](../../research/holography/common/settled/sky/METRIC.md).
On each fresh offer write admission or blank, and on admission a polar
sign. Separately take two sharp AC turns of a neutral against a vacancy,
at flux zero. Each produces a fair placement from either initial side.
Treat AC as a +1 step, CA as −1 and identical reports as zero.

1. Keep the running sum of those steps. Mark once on return to zero
   **or** admission, including simultaneous events just once. Reset
   the sum on each mark.
2. At an admission attach that sign to all pending marks since the
   previous admission, including the new mark. Count all offers.
   As a control attach it to the admission alone.

[Simulation](tally_gradient.py) uses independent offers with probability
$q$ and independent conditional sign mean $r$. Fair draws implement
the AC probabilities. The supplied 32-bit selectors for admission and
sharp A or C placement can also use fresh fair bits. Helper costs and
preparation are separate from the offer clock. This replay uses new
ordered trials. It does not impute an order or independence to previously
aggregated visits of a surviving path.

Write $A$ for marks per offer and $B$ for signed marks per offer.
A run of $L$ offers up to and including admission is geometric with
mean $1/q$. Before admission the sum returns at step $j$ with probability
$\binom{2j}j/4^j$ independently of surviving that long. Hence the mean
marks per run are $1+\sum_{j\ge1}(1-q)^j\binom{2j}j/4^j=1/\sqrt q$.
Thus $A=\sqrt q$, $B=r\sqrt q$ and raw signs give $qr$.

Use settings $i=14,18$ with $\chi_i=i\pi/48$, $r_i=\sin\chi_i$.
To test the reader at a resolvable contrast set $q_i=1/2+h_i/8$
from the [stop-20 loading programme](relay_lapse.md), with both
tickets rounded to 32 bits. This finite extension of the tangent
is supplied. It is no measurement of a finite gravitational response.

| Setting | Offers through $2^{22}$ admissions | $A$ | $B$ | Raw |
|---|---:|---:|---:|---:|
| 14 | 5,808,223 | .84963 | .67413 | .57301 |
| 18 | 7,361,357 | .75491 | .69740 | .52633 |

[Counts](tally_gradient.json) · [Checks](test_tally_gradient.py).
Every rate error is below .01 with joint failure below $5\,10^{-10}$.
For any reward $Y$ with limiting rate $b$, $X=Y-bL$ has mean zero
and $|X|\le2L$. Since $E L^j\le j!/q^j$ by the rising factorial
bound, $\log E e^{tX}\le(2t/q)^2/(1-2|t|/q)$ for $2|t|<q$.
For $n$ independent runs a two-sided Chernoff bound on $|\sum X|$
is $2(2\sqrt{24n}+24)/q$ except with probability $2e^{-24}$.
Divide by observed offers. The six bands resolve the opposite signs
of the two differences despite repeated use of a sign inside each run.

## 2b · What the difference predicts

For settings $\chi\pm d$ compare
$$
 D=\frac{B_+-B_-}{(A_++A_-)\sin d}.
$$
This gives **.11115** from the records and **−.22288** replacing
$B$ by raw signs. At equal $q$, $D=\cos\chi$ exactly in the rate law.
For $q=q_0(1+2\epsilon h)$ the log slope is
$\tan\chi\,(h_+-h_-)/(2\tan d)$. It approaches $r\,dh/dr$.
Halving $d=\pi/24$ six times at $\chi=\pi/3$ for the smooth loading
profile puts the slope within .0001 of −8.05984. Take long records
before refinement. The finite-rate error grows as $1/\sin d$.

On the Fisher spatial interpretation $B$ is proportional to areal
radius, and $A\,d\chi$ to radial length at first order. Thus this
limit reads $dR_{\rm areal}/d\ell=\sqrt f$. It predicts the
[static vacuum lapse ratio](exterior_clocks.md) **if** the additional
radial balance holds. A pressure variation can leave the entire
spatial comparison intact and change the lapse. The signed marks
yield a spatial gradient, with no independent proper-time identification.

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.tally_gradient"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_tally_gradient"
```
