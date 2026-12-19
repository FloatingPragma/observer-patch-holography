# How much kick can the analogue readings hide?

**At the primitive action the proposed reciprocal instrument adds
too much noise.** Combining each closing with the next opening
lets two receivers test this on all 420 active writes without a
long forecast of the field. Most of the discrimination comes from
the loop probe. The hand contribution alone falls short of the
pooled decision threshold. A sufficiently small action still fits.

[Reader](impulse_noise.py) · [Independent checks](test_impulse_noise.py)
· [Finite algebra](ImpulseNoise.lean) · [Hand paths](HAND_ROUTES.md)
· [A different test of the incoming field](CURRENT_CLOCK.md)

## 1 and 2a · Observers and instruments

Use the [eight Spindle deliveries](manifest.json), LF SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
Observers 0 and 79 on L1 or 0 and 319 on L2 compare
the same active records. Keep one copy. Condition on the settings,
ordered load reports and opening differences. The settings ignore
hand outcomes. The two opening errors have equal Gaussian variances,
so their difference is independent of the average. Combine independent
histories externally. The [matched Loom inputs](HAND_ROUTES.md)
give the same analogue statistic. They add no independent exposure.

Use the three dipole and five quadrupole components of the
[measured frame](../unison_loom/SURFACE.md). For each component
use the [incoming comparison](NULL_CURRENT.md) with $h=1/3$,

$$
Y_t=(C_t+O_{t+1})/2,\quad Y_T=C_T,\quad Y_0=0,\qquad
y_t=Y_t-Y_{t-1}+hkG_t-J_t .
$$

Here the average applies only for $1\le t<T$. Closing $C$ and
the next opening $O$ measure the same momentum. The preparation
sets initial momentum to zero. The measured loop force cancels
the force in the step, including the nonlinear drive.
Under the native ideal meters the residual is centred Gaussian.
For one component the covariance is

$$
V=D\,\operatorname{diag}(1.5,\ldots,1.5,3)D^\top+
3\alpha h^2k^2 I
$$

with $D$ the first difference from zero. Stack the eight independent
components in write order. This retains the time correlations from
using a paired report in two increments.

## 2b · The reciprocal alternative

Use the [reciprocal coupling](RECIPROCAL.md) and its Gaussian probes.
Let $a=6\epsilon$ be the common public commutator coefficient,
$0\le a\le1$. In the unit response example $a=1/q$ for integer
power $q$. The following variance test needs no thermal clock,
choice of unseen turns or assignment of a physical duration.

* A loop probe contributes variance $a^2 k^2/(12\alpha)$
  to the momentum. Write $a^2 P$ for this diagonal covariance.
  Opening and closing kicks change the coordinate. Its later
  force cancels against the loop report. The imprecision of each
  loop pointer and its conjugate kick enter only the same residual
  coordinate. Any real linear combination of the outputs therefore
  uses one quadrature per independent Gaussian pointer. Zero
  symmetrized cross covariance gives the stated variance.
* After summing over signs, [each carried hand](HAND_ROUTES.md)
  adds an independent centred shift $\pm a t_i$ with
  $t_i=(5/12)T_i$ projected into the eight modes and zero
  outside its write. A path can include several crossings.
  Set $H=\sum_i t_i t_i^\top$. This retains correlations
  between bands.
* Allow an additional independent shift, including an initial
  momentum or a deterministic error in the drive. The force
  must enter both readings with the same coefficient. The
  joint test assumes the same $a$ on all eight modes and
  histories. It does not cover a response adjusted to cancel
  individual probe or hand errors.

The pointer control uses only $P$ and allows any independent
hand disturbance. The hand control uses only $H$ and allows any
independent additional probe disturbance. No [incoming current
noise](NULL_CURRENT.md) is added.

## Why the discrete kicks need their own calculation

Set $A=P+H$ or retain one component for a control. In the
generalized eigenbasis $Q^\top A Q=\operatorname{diag}(d)$,
$Q^\top V Q=I$, use filters at powers $p=1,2$.
Put $w_j=d_j/(p^2+d_j)$, $W=Q\operatorname{diag}(w)Q^\top$ and

$$
s_p=-\frac12\sum_j\log(1-w_j)-\frac12 y^\top W y .
$$

This is a Gaussian comparison statistic. The independent fair
kicks have a different law. To bound the expectation of $\exp s_p$
write $\exp(-y^\top W y/2)$ as the average of $\exp(i g^\top y)$
over $g\sim N(0,W)$. The characteristic function of the additional
independent shift has modulus at most one. On the region where
every $|g^\top t_i|\le\pi/2$, the product of kick factors is bounded
by $\exp(-a^2g^\top H g/2)$. Indeed $|\cos x|\le e^{-x^2/2}$
there by integrating $\tan x\ge x$ for positive $x$ and using
symmetry. Extending the positive Gaussian integral to the whole
space gives the first term of

$$
F_p(a)=
\prod_j[1+((pa)^2-1)w_j^2]^{-1/2}
+\prod_j(1-w_j^2)^{-1/2}
\sum_i 2\Phi\left(-\frac{\pi}{2\sqrt{t_i^\top U t_i}}\right),
\quad U=Q\operatorname{diag}\left(\frac{w_j}{1+w_j}\right)Q^\top .
$$

For the second term discard the extra kick factors and bound
the union of the omitted tails after tilting by the native
Gaussian alone. This changes $W$ to $U$ in the auxiliary
Fourier integral. $\Phi$ is the standard normal distribution
function. A zero variance contributes zero tail. The sum is
empty in the pointer control. The derivation allows singular $W$.

Thus $\exp(s_p)/F_p(a)$ has expectation at most one under
the tested alternative. Take the product over histories at
each fixed filter and average the two products with equal weight.
This gives one nonnegative statistic $E(a)$ with the same
expectation bound. It increases with $a$. Markov's inequality
bounds the probability of $E(a)\ge20$ by 0.05 for any true
$a$. Inverting the same curve avoids searching over fitted
filter powers. The archive was explored during the design.
These are nominal fixed-procedure bounds, without correction
for the wider research programme.

## What was measured?

| Disturbances tested | $\log E(1)$ | $\log E(1/2)$ | Upper $a$ at 20 |
|---|---:|---:|---:|
| Pointer and hands | 34.359 | 3.707 | 0.470 |
| Pointer only | 27.094 | 2.672 | 0.518 |
| Hands only | 2.737 | 0.089 | 1 |
| Hands, separate writes | −0.021 | −0.041 | 1 |

The last comparison uses $C_t-O_t+hkG_t-J_t$ within each
write, with meter variance $6+3\alpha h^2 k^2$. Pairing improves
the hand comparison on these data. The combined curve crosses
40 at 0.49926. At quarter action its log value is −0.901.
In the unit response example powers 1 and 2 fail the combined
test at 20. The example at power 4 survives. This does not
select a positive action, measure a force from the hand or
give a rest energy. In particular the native zero feedback
law remains available.

The [checks](test_impulse_noise.py) use cumulative measurements
in seam coordinates, an eight-dimensional innovations recursion
and the other endpoint's transfer report. They also integrate
all sign configurations in a small example with a measurable
Fourier correction. The reported numbers use floating point.

~~~sh
python -B -m model.candidate_laws.unison_spindle.impulse_noise
python -B -m pytest -q model/candidate_laws/unison_spindle/test_impulse_noise.py
~~~
