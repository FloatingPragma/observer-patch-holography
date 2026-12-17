# What the signed arrival can see across charge sectors

**OW-23 · 2a.** A price that is invisible to every sharp stop in
[the held-pair comparison](site_gate.md) changes a signed probability
at the same gateway from **.25681 to .27087**. A second bias separates
it from a fixed phase of the reference. This tests a particular
alternative. A holding phase that follows both the charge and the bias
can still imitate it.

[Replay](site_phase.py) · [Counts and settings](site_phase.json) ·
[Independent return-link check](test_site_phase.py)

## The first two local readings

**2b.** On the same [World registration](cut_modes.md), add 1597150000
to the suffixes below. Level 202 job `20261216-v5-r13952-02`, shot 0,
manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Send from B (1113) to A (1115), opposite the earlier orientation.
Their mouths 8 and 10 and registered triples give chart 30.
Use fresh copies with the [v5 signed arrival detector](../../SPEC.md#release-and-detection)
at the end of the primary ($n=0$) or after one more isolated free
comparison ($n=1$), without a placement read in between.
The $n=1$ composition and its calibration are supplied follow-ups.
There is no sibling appointment for a moved stock.

* Give B one single coherently paired with the [compensating stocks and
  links](../../../reciprocal_seam_v4/CELL.md#source-and-reference).
  All five labels have equal weight. Park the four complementary
  singles in ascending order on 790,796,785,787 branching from B,
  with cumulative outward fields starting at the initial charge $q$.
  Include their four waiting prices. A starts vacant.
* For input field $e=0,-1,-2$ on BA, park $-e$ positives on the two
  leaves 1112,1114 of A. Use labels 444,511,514 respectively on
  1118,1106,1107 out of B. Fill unused leaves with 4. The two
  compensating totals are $-e,e$. Their link phases are common across
  labels. Observer 0 at 1118 participates only as a held supply.
* Only BA receives the primary. The two private routes are incoherent
  with each other. Within each, keep the input label, link and reference
  coherent. Count **arrival and plus** per attempt, including all
  failures in the denominator. Use the corrected arm of the
  [registered detector](../../checks.py) for the six zero-based
  (trial, blade) settings (0,3), (76,2), (112,3), (22,2), (76,3),
  (153,2). On returning label $k$, the field differs from its initial
  value by $q_k-q$, so the same signed formula applies at each bias.

## Remove the reference phase

Let $z_q$ contain the two arriving amplitudes for one input label,
one entry per private route. The three colours have identical columns
in this preparation. The primary gives two placements of equal weight.
The two entries are therefore a unitary row divided by $\sqrt2$,
up to the common phase of that label. Thus $z_q^*z_q=1/2$ even when
the electric prices differ. With these diagonal entries known,
the six plus rates are affine in the real and imaginary parts of
$C_{qr}=z_q^*z_r$ for pairs $(1,0),(1,-3),(0,-3)$.
The [response formula](../../../reciprocal_seam_v4/delivery.py)
evaluated on basis vectors, sums and sums with $i$ fixes this matrix
by polarization. Its least singular value exceeds .018. An unread
charge copy kills all three coherences while preserving all arrivals.

For $d_q=χ[(e-q)^2-e^2]/2$, $w_q^2=g^2+d_q^2$, the normalized
arrival row after one comparison, omitting common phases, is
$$
 u_q=e^{-i d_q}\big(i g\operatorname{sinc}w_q,
              \cos w_q-i d_q\operatorname{sinc}w_q\big).
$$
This follows by exponentiating the two orders, with diagonal
$(-d_q,d_q)$ after centring. Use $p,s$ from the reversed BA
[sharp and strict calibration](site_gate.md) on AB at field +1,
$t=(s-1/2)/p$, $v=\sqrt{1+t^2}$, $g=\arcsin(v\sqrt p)/v$,
$χ=2gt/3$. Transfer these positive short-branch coefficients across
preparations. No physical duration enters.

For each pair form $D_e=(C_{qr}(e,1)/C_{qr}(e,0))/(u_q^*u_r)$.
The first ratio removes any initial relative phase shared by the two
stops, even one depending on the bias. $D_e/D_0$ also removes the
relative waiting phase provided it is independent of the bias.
This requires the stated primary amplitudes on **both** routes.

| BA bias | First plus rate at 1 | Measured phase of $C_{1,-3}(1)/C_{1,-3}(0)$ |
|---|---:|---:|
| 0 | .256810 | .022714 |
| −1 | .252267 | .083333 |
| −2 held | .247741 | .143951 |

## A counterexample to sharp-only inference

Add $βL$ to the internal field price in exchange units, $L$ the edge
Laplacian in [the mode test](site_free.md), and compensate each charge
by $-2βN_i q_i$ using the effective exterior $N=(e-q,-e)$.
The added generator on this pair is the scalar
$gβ[(e-q)^2+e^2+q^2]$. All sharp readings on that sector agree.
But now
$$
 D_e/D_0=\exp(2i gβ e(r-q)).
$$
At $β=.01$ the first rate at zero bias becomes .27087 with the same
compensator. At bias −1 the three predicted residual angles are
$.01g(2,8,6)$, and bias −2 must double each. The simulated v5
residuals are all below $10^{-12}$ in absolute value.

With $10^{-7}$ absolute error on every probability, including systematics,
each complex $C$ error is below $\sqrt6\,10^{-7}/.018$. Their nominal
moduli exceed .499. The calibration gives $|δg|<2\,10^{-7}$,
$|δχ|<1.3\,10^{-7}$. Duhamel bounds each unitary error by
$2|δg|+9|δχ|$, and each row overlap error by twice this, at
modulus above .999. Summing four coherence angle errors and two
overlap errors gives less than .000116 radian. The unit charge
difference at −1 then selects the nearest turn of $2gβ$ and the
four-unit difference at −2 bounds the distance of $β$ from
$\pi\mathbb Z/g$ below **.0000093**. These are required resolutions
and a numerical detector calibration. The turn ambiguity is real.

**Limit.** This targets the linear compensation rule on the isolated
edge. Applying the bound on the four-home line requires a common
coefficient across released paths. A further price
$-gβ\sum N_i^2$ leaves only an inventory phase, indistinguishable here
from a charge-dependent holding phase. A bias-dependent drift could
likewise cancel the entire signal. The calibrated reference and
orientation transfer are essential. No physical running threshold,
absolute work standard or rest price follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -W error -m "$p.site_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_site_phase"
~~~
