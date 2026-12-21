# Does changing the radial geometry restore a single layer?

**On Thread L3-1513001 a single fixed logarithmic depth fails in
three classes of radial models.** Each class permits changes of
geometry, gain and radial weighting between the recorded cuts.
On L3-1503001 the same tests disfavor the boundary alone but
leave a single interior depth open. The two histories stay separate.

[Measured intervals](limits.json) · [Original comparison](PLAN.md) ·
[Calculation](warped.py) · [Depth bounds](warped.json) ·
[Checks](test_warped.py)

## 2a · What enters the inference

This is a follow-up chosen **after** inspecting the measured band
intervals. Home 0 and home 1279 check the same Thread delivery on
each opening. The inputs are the [angular projections](project.py)
of the next opening averages and the actual load changes since
initialization at active labels 1–271 or 1–4,517. A label counts
$\pi/(6\log 3)$ on the stated active origin reference. Reading
a profile at aligned labels assumes an instantaneous comparison.
We reuse the [paired cuts and error intervals](radius.py). No new
sample or narrower error allowance enters.

Suppose that on each cut a regular source-free radial region extends
from the centre to an outer boundary $R$. In proper radial units use
spatial line element $dr^2+w(r)^2 d\Omega^2$, $w>0$ away from zero.
Take $w(r)\sim r$ at the centre and positive coefficient $\mu(r)$
finite and regular there. The angular operator here is supplied by
the comparison, with eigenvalues $L=\nu(\nu+1)=2\lambda/\lambda_1$.
It is a finite angular model. Its noninteger degrees generally
differ from those on the smooth round sphere.

Let $f$ be the regular positive radial solution for a nonconstant
mode. Assume
$$
 (\mu w^2 f')'=L\mu f,\qquad
 \lim_{r\downarrow0} w f'/f=\nu.
$$
Normalize the outer normal flux coefficient $\mu(R)w(R)^2 f'(R)$
to the measured **change** of that mode's occupation from the
opening, allowing an overall gain. Use one unit of positive boundary
input to compute responses. The signed mode amplitudes then enter
linearly. The tangential flux through a cone side per unit proper
radial length is $\sqrt L\,\mu f$. In particular $w$ from the
side's area cancels $1/w$ from the angular gradient. Since
$\mu w^2f'$ vanishes at the centre, integrating all layers gives
$1/\sqrt L$ for this input, for **every** such $w,\mu$. The
constant scale converting to $1/\sqrt\lambda$ is common to all
modes. A pure surface response still gives the integrated reading.

Flat empty space has $w=r,\mu=1$. In a static metric
$-N(r)^2dt^2+dr^2+w^2d\Omega^2$, an electrostatic potential with
no interior charge has $\mu=1/N$ in this equation. Indeed the
measured electric gradient has the factor $1/N$ and its spatial
divergence vanishes. A radial permittivity would also enter
$\mu$. These are conditional constitutive choices. Recovering
$\mu$ alone would not distinguish them.

## 2b · The radial inequality

Use dimensionless depth and rate
$$
 d=\int_r^R \frac{du}{w(u)},\quad \tau=-d,\quad
 \gamma=\frac{d\log(\mu w)}{d\tau}
        =w'+w\mu'/\mu,\qquad h_L=\frac{d\log f}{d\tau}.
$$
Depth increases inward. Flat space gives $d=\log(R/r)$. In
general this measures a log ratio of isotropic radii. Neither a
light-travel time nor a proper distance is determined by $d$.
For the electrostatic example $\gamma=w'-wN'/N$. In particular
constant lapse and nondecreasing concave $w$ with regular centre
give $0\le\gamma\le1$.

Differentiation gives
$$
 \dot h_L=L-h_L^2-\gamma h_L,\qquad
 k_c(L)=\frac{\sqrt{c^2+4L}-c}{2}.
$$
Assume $a\le\gamma\le b$ everywhere with $0\le a\le1\le b$.
Then $k_b(L)\le h_L\le k_a(L)$. The centre limit is
$\nu=k_1(L)$. At the lower endpoint the derivative points up,
at the upper endpoint down. Equivalently,
$\dot{(h_L-k_c)}+(h_L+k_c+\gamma)(h_L-k_c)=(c-\gamma)k_c$.
Integrating from the regular centre proves both comparisons,
including equality at a limiting endpoint.

The local cone flux relative to the integrated flux has a common
factor $\mu(r)/(\mu(R)w(R))$ and a remaining factor
$$
 K_L(d)=\frac{L}{h_L(0)}
 \exp\left(-\int_{-d}^0 h_L(\tau)\,d\tau\right).
$$
Here $h_L(0)$ is evaluated at the outer boundary $\tau=0$.
Thus with $E_c(L,d)=L\exp(-k_c d)/k_c$,
$$
 E_a(L,d)\le K_L(d)\le E_b(L,d).
$$
At $a=b=1$ this reduces exactly to $(\nu+1)(r/R)^\nu$.
The common factor can be absorbed into any positive layer measure.

For $H>L$, $h_H>h_L$ throughout. Their difference starts positive,
and at a zero its derivative would be $H-L>0$. Therefore the
**actual** ratio $K_H/K_L$ decreases with depth. The same holds for
a ratio of positive weighted band sums when every high mode lies
above every low mode. Differentiate the log ratio and compare the
two weighted averages of $h$. This uses the same radial profile
for all modes on each cut. The bounding curves need not themselves
have ordered slopes across bands.

## From individual layers to measured ratios

For a pair of cuts with predictors $p_1,p_2$ in one repeated
eigenspace, let $r_*$ be the projection of $p_1-p_2$ off
$p_1+p_2$. Then
$2r_*\cdot p_1=-2r_*\cdot p_2=\|r_*\|^2$.
The two weights can therefore multiply **different** positive
responses. The reader evaluates the two inner products separately
and checks nonnegativity before normalizing by total projected
band power. When nearly equal cuts give a negative weight through
cancellation, it repeats the projection and both signed products
in exact fractions of the same floating-point inputs. Both products
must equal the exact squared norm. Over the whole history the sum
of absolute changes to both weights, discrepancies with computed
power and rounding back to binary64 must fit within one spacing
at the band power threshold $10^{-12}$. This limits the total
change in weights divided by any retained band power to less
than $2^{-52}$. Temporal weights are common to the two bands.
The measured differences cancel any time-independent additive
offset *after* the gain. An offset multiplied by an unknown
time-varying gain falls outside this argument.

The total high-to-low ratio is a weighted average of individual
ratios over cuts and contributing layers, weighted by their low
responses. At a trial depth $d_0$:

- If every contribution has $d\le d_0$, each ratio is at least
  the ratio at $d_0$ for that cut. Bound this from below using
  high $E_a$ over low $E_b$. If even the minimum exceeds the
  measured upper limit, some contribution requires $d>d_0$.
- For $d\ge d_0$ use high $E_b$ over low $E_a$. If the maximum
  falls below the measured lower limit, some contribution
  requires $d<d_0$.

These are conditional consequences of the same simultaneous
four-standard-error intervals as the flat comparison. The
[$10^{-7}$ meter allowance](radius.py) stays in force. Each
separation must additionally exceed $10^{-6}$ in ratio units.
The smallest actual gap is above 0.0058. Two eigenspace
computations agree on the bounds within $5\times10^{-14}$.
These numerical checks provide no formal floating-point error proof.

| Start | Allowed $\gamma$ | Some depth above | Some depth below | Required spread exceeds |
|---|---|---:|---:|---:|
| 1503001 | [0,1] | 0.070 | 0.111 | open |
| 1503001 | [0.75,1.25] | 0.070 | 0.105 | open |
| 1503001 | [1,2] | 0.055 | 0.109 | open |
| 1513001 | [0,1] | 0.135 | 0.102 | 0.033 |
| 1513001 | [0.75,1.25] | 0.138 | 0.096 | 0.042 |
| 1513001 | [1,2] | 0.105 | 0.100 | 0.005 |

For example, on 1513001 with $\gamma\in[0,1]$, bands 1 and 4 at
$d=0.135$ give a minimum ratio above 1.5104 against an upper limit
below 1.5036. Bands 5 and 6 at $d=0.102$ give a maximum below
0.7487 against a lower limit above 0.7559. The second bound uses
the shortest angular scales. It cannot be carried to a low-mode
continuum without a separate calibration.

The required spread concerns the union of contributing depths
across cuts. A single moving layer, multiple layers, a changing
coordinate scale or the original surface reading remain possible.
No $\gamma$, lapse, independent depth or curvature has been measured.
These tests supply no weighed source, volume or gravitational response.

~~~sh
python -B -m model.candidate_laws.unison_thread.radial.warped
python -B -m pytest -q model/candidate_laws/unison_thread/radial/test_warped.py
~~~
