# A charged pair changes its response with observation time

**OW-23 · 2a.** Home 1513561408 measures a strict birth excess that
grows from .007789 to .022221 under a change of stopping rule. The
charge oscillation in an independent sharp preparation predicts the
scale of this change. Dividing out that response leaves the same
signed electric to exchange ratio. An unread intermediate question
can even reverse the apparent sign. Four local frequencies expose it.

[Replay](polarization.py) · [Results](polarization.json) ·
[Checks](test_polarization.py) · [Law](../../SPEC.md#primary)

## One location, two incoming load reports

**2b.** The [World registrations](../row_04/pair_sites.py) on Level 202
v5 job `20261216-v5-r13952-02`, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`
give the first ascending pair in lexicographic order with charges
$(0,-3)$ and both isolation flags. The seven opening differences
from 1513561408 to 1513561920 are $(-1,-1,-1,-1,1,1,1)$.
All four charts distinguish the homes. All other enrolled neighbours
are doubles in the terminal records. Count further matched visits at
the first home. No chart length, common time origin or seconds enter.

On fresh copies start the link at zero. In sharp arm $P$ the two
singles 45 are retained. In strict arm $A$ replace them by 06 with
the same charges. Give this link the [primary comparison](../../dynamics.py)
in isolation. Both strict collar outcomes produce
$(|45,0⟩-|54,-3⟩)/√2$. Keep each receipt, with no selection and
no external phase reference. Release the two singles and link together,
holding the exterior fixed. At the stop ask only whether the first home
has charge $-3$. This also determines its outgoing flux. The strict
excess $b_n=A_n-1/2$ gives a change $-3b_n$ in mean link flux from
its release value. Copying the charge at release makes $b_n=0$.

The sharp counts at visits 1, 2, 103 and 257 are the
[Collider follow-ups](../row_04/pair_window.json). Check them against
the independent simulation. All strict rates, longer stops and field
reversals here are new simulated probabilities. The strict launch
uses the same registered homes and internal link as the sharp one.
It is a supplied preparation after isolation. No claim is made that
changing the initial loads before the full sphere pass would leave the
other contacts unchanged. Repetition, work and detector access are supplied.

## Predict the change without any strict rates

In the displayed order basis the registered action after scalar removal
has generator $-gX-dZ$, $d=9χ/2$. Define $w²=g²+d²$ and
$c=\cos(2w)$. Exponentiation gives

$$
P_n=(g/w)^2\sin^2(nw),\qquad b_n=(d/g)P_n.
$$

The [twelve-home calibration](../row_04/WAIT_CLOCK.md) supplies
$g=.7853981634$, $d=.0416666667$ per matched write on the short branch,
using the sign checked on separate trees. A pair alone never waits.
The signed ratio transfers even if the duration changes by a common
factor for both coefficients. Substituting initial field $+3$ instead
of zero exchanges the two diagonal prices and reverses $b_n$ at
fixed $P_n$. This changes the exterior setting.

As in the [boundary kernel](return_kernel.md), eliminate the hidden
motion. Here the elimination closes on probabilities. Either sequence
$h=P,b$ satisfies $h_0=0$ and
$h_{n+1}-2c h_n+h_{n-1}=2h_1$ for $n≥1$. This is the fixed-endpoint
equation of the reduced quadratic functional
$\sum_n[(h_{n+1}-h_n)^2/2-μ² h_n^2/2+2h_1h_n]$,
where $μ²=2(1-c)=4-P_2/P_1$. Its overall normalization has no work
interpretation from these data.

Choose a terminal stop independently, continuing with probability $z$
from each age including zero. For the uncapped geometric average
$\bar h=(1-z)\sum_{n≥0}z^nh_n$, summing the recurrence yields

$$
\frac{2\bar h}{1+z}=\frac{2h_1}{Q²+μ²},\qquad Q²=(1-z)^2/z.
$$

The factor on the left accounts for sampling the step from age zero.
The normalized response reaches half its slow limit at $Q²=μ²$.
The first two sharp banks give **$μ²=2.004418±.0000014$**. Use
$b_1=(d/g)P_1$ to predict the full strict response.

| Continue $z$ | $Q²$ | Sharp rate | Strict excess | $2\bar b/(9\bar P)$ |
|---|---:|---:|---:|---:|
| .25 | 2.25 | .146817 | .007789 | .01178926 |
| .50 | .50 | .299290 | .015878 | .01178926 |
| .75 | 1/12 | .418858 | .022221 | .01178926 |

Stop any remaining trial at 64. The error per rate is at most $z^{64}$.
Allowing [sharp errors](pair_spectrum.md) .000000175 and guide
errors .0000021 and .0000162 in $g,d$, the three excess predictions
differ from replay by under .000009, including this tail. The same
ratio holds under **any** common stopping distribution independent of
the release with nonzero sharp transfer. These are temporal windows
of a prepared oscillation. $Q$ does not measure spatial momentum.

## Can an unknown exchange phase hide a different ratio?

Allow an arbitrary two-order unitary for each block length $L$, repeated
twice within that test. Up to a scalar write it as
$\exp[iΩ(xX+yY+zZ)/2]$ with unit axis. Here $z$ denotes an axis
component. Set $p=P_L$, $a=b_L$, $p'=P_{2L}$, $a'=b_{2L}$.
Rotation of the two known launches gives
$2p=(x²+y²)(1-C)$ and $2a=xz(1-C)+y\sin Ω$, $C=\cos Ω$.
The double-angle formulas give

$$
 C=p'/(2p)-1,\quad Y_s=(p'/p)a-a'=y\sin Ω,\quad
 y²=Y_s²/(1-C²),\quad x²=2p/(1-C)-y²,\quad xz=(2a-Y_s)/(1-C).
$$

This requires $p>0$, $|C|<1$ and $x²>0$ for the ratio.
No frequency lift is required. The observable ratio $2(xz)/(9x²)$
is $χ/g$ for the registered real exchange and electric diagonal.
A one-link diagonal of another origin is indistinguishable at fixed bias.
Any unitary fitting these rates also needs
$D=(xz)^2-x²[1-2p/(1-C)]=0$.

| Block $L$ | $A_L$ | $A_{2L}$ | $A_{2L}$ with unread copy at $L$ |
|---:|---:|---:|---:|
| 1 | .526510 | .552902 | .500016 |
| 103 | .520485 | .550211 | .504665 |
| 257 | .540674 | .537608 | .478305 |

With .00001 absolute error per rate, using the sharp banks wherever
available, all three separate inversions give **.011789255 ± .000018**
and $|y|<.000038$. This precision is a detector requirement for the new
arms. A competing phase of the exchange relative to the strict input
can match **all sharp stops and $A_1$**. Rotate the transverse axis
by $φ$ with $\tan(φ/2)=\sin(2w)/[(d/w)(1-c)]$.
It predicts $A_2=.447161$ and fails by over .1057.

After a copy at $L$, the second block transports classical populations,
giving $p'=2p(1-p)$ and $a'=a(1-2p)$. This can fake a sign change at
514. All three controls give **$D<-.11$** including the same errors.
The exclusion applies to a repeated unitary on these two orders, with
the specified preparations and stable charge detector. It leaves devices
with additional memory open. The measured pole belongs to this pair.
A common coupling varying with physical resolution and an onset from
the lightest charged excitation have yet to be established.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -m "$p.polarization"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_polarization"
~~~
