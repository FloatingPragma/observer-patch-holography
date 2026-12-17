# A shared rate that survives extra losses

**2a · Observable.** Measure how much of $g_3=1-2r^2$ remains after one admitted comparison. The [radial relay](../survival/README.md) and the [reflected sky walk](README.md) share this mode. Its relaxation sets their relative exposure even under arbitrary constant extra killing. A three-station example matches **two** radial modes exactly in the ideal kernels. The measured first mode predicts a held second frequency, with a higher mode as a control.

**2b · Scope.** The common rate fixes an action gain for the projected response in the specified calibration. At finite spacing, normalizing a mode and normalizing a spatial flux give different gains. Both converge to the same convention. Neither converts an exchange to seconds or forces the physical curvature response of an admitted report.

[Reader](rates.py) · [Receipt](rates.json) · [Independent tests](test_rates.py)

## Shared modes

Write $r=\sin\chi$, $z=\cos(2\chi)$, $g_3=z$ and $g_5=4z^2-1$. The subscripts refer to the odd harmonics **before** dividing by the clock. Indeed $N g_{2j-1}$ is proportional to $\sin(2j\chi)/\sin\chi$ for $j=1,2,3$, where $N=\cos\chi$. After division the constant, $g_3$ and $g_5$ have positive generator losses $0,12,32$ by direct application of the sky operator. In particular $g_3=-2(r^2-1/2)$ and $u_xu_y$ share loss 12. Comparing centre to plus sees both. Opposite displacements give zero contrast on both.

On the ladder set $\theta=\pi/n$, $x=\cos\theta$. The conditioned step $Q$ acts on $g_3,g_5$ by factors $b_3,b_5$ obtained by dividing the second and third sine multipliers by the first. The sky factors follow from the [odd spectrum](README.md#all-angular-modes-including-the-two-localized-sources). Write $D=(1-b_5)/(1-b_3)$.

| Step | $b_3$ | $D$ |
|---|---|---|
| Radial | $2x^2/(1+x)$ | $4x(1+x)/(1+2x)$ |
| Reflected sky, order $m\ge3$ | $(m-1)(m-2)/[(m+4)(m+5)]$ | $8(m^2+3m+17)/[3(m+6)(m+7)]$ |

If each proposal step independently survives with additional probability $s>0$, a surviving string of length $d$ gets factor $s^d$ whatever its first direction. Thus both $b$'s survive unchanged. The ground survival factor scales by $s$. A deliberate hold, by contrast, multiplies **both losses** by the chance of attempting a move and preserves $D$.

**Exact bridge.** At $n=4$ there are three interior stations and $D=2$. The sky equation reduces to $(m-29)(m+2)=0$. Use order 29. Keep the radial step with probability $(61/187)(1+\sqrt2)$, otherwise stay. Both operators have multipliers $126/187,65/187$. Every polynomial through degree two in $r^2$ is in their common span with the constant. Starting at any shared radius the two predicted expectations agree after any number of such steps. The exact statement uses long survival, the uniform sky proposal law and exact pilots. It does not identify entire path laws.

For every $n\ge4$ the radial ratio belongs to $[2,8/3)$. The sky ratio increases strictly from 2 toward $8/3$ for $m\ge29$. Mix the two adjacent orders bracketing $D$, selecting the order **before** attempting a complete admitted step. Choose the unique mixing fraction setting the mean of $(1-b_5)-D(1-b_3)$ to zero. Slow the faster step by independent holds to match $1-b_3$. This gives exact two-mode matching at each finite grid in the same ideal laws. At 24 intervals the orders are 1391 and 1392. This is a spectral calculation only. The finite word panel cannot be assumed to resolve such narrow kernels.

## Measured check

Use the [same v5 World opening](../scatter/RADII.md), fork 204, Level 202 job 20261216-v5-r13952-02, seed 2026120202 shot 0, [manifest](../../../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. These are simulated follow-ups on D B A C X Z U T. Use the marked active alternatives on copies. Clock and angular pilots, survivor selection and holds are supplied apparatus. No area or entropy response enters.

1. A and C take paired sharp outcomes as in the [direct audit](../survival/AUDIT.md), with boundaries 0 and 4. Of $2^{20}$ proposals at station 1, keep the first step of every string surviving 13 steps. The first-mode ratio is simply the fraction staying there, **.58738**. Adding independent survival $15/16$ per step gives **.58410**, with survivors falling from 114,169 to 49,182. Integer continuation counts give .58578644, within $10^{-9}$ of the long-window factor.
2. Replay 65,536 marked 64-turn scatter programs with the signed and paired-clock pilots of [the sky trial](receipt.json). Retain all 17 clipped zero-clock words at zero acceptance. Draw $2^{22}$ admitted endpoints per start by the order-29 ticket probabilities on this fixed list. Admission counts and misses use multinomial and negative-binomial draws. On independent copies of every candidate word record eight fresh banks of three signs with $2^{24}$ trials per sign. This amounts to about 26.4 trillion simulated outcomes in aggregate. No new full archive was generated.
3. The centre gives $b_3=.672376$. This and the first radial reading alone set the empirical radial attempt probability to **.79402**. The matched exposure is $(1-b_3)/12=.0273020$. From the middle station, independently keep that fraction of successful radial steps. The displaced sky settings and radial midpoint have $g_5=-1$. The held factor is the negative mean of the resulting $g_5$.

| Test | AC ladder | Sky plus | Sky minus | Ideal matched |
|---|---:|---:|---:|---:|
| Held $b_5$ | .34081 | .35262 | .34373 | .34759 |
| Held $4E[u_xu_y]$ | — | .67388 | .67113 | .67380 |
| $E[g_9]$ | .34081 | .05305 | .03554 | .34759 radial, .04042 sky |

The control $g_9=16z^4-12z^2+1$ equals $-g_5$ at all three ladder nodes. The sky multiplier is $483/11951$. This separates the two mechanisms even at matched low rates. The two held $b_5$ differences from AC lie within the summed sampling widths. Finite rows remain different from the continuum predictions.

**Errors.** For one proposal, use $1-2A\cdot B$ with two independent sign-mean triples for an unbiased $z$. Use independent factors for powers through four. With $S$ signs per component its variance is bounded by $V=8/S+12/S^2$. A product of $j$ independent factors has standard deviation at most $s_j=\sqrt{(1+V)^j-1}$. Thus use $s_1,4s_2,16s_4+12s_2$ for the radial scores. Multiply by the Euclidean norm of the realized frequencies of the admitted words, since the same fresh estimates serve all repeats. Chebyshev on those errors and Hoeffding on the exact-score sampling each spend .004 over twelve entries. The three AC proportions use .001 jointly by Hoeffding conditional on survival. This bounds sampling around the finite experiments, conditional on their pilots. The held widths are .01038 radial and .00668 sky for $b_5$, below .02888 sky for $g_9$. No angular mixing error is included.

## What fixes the gain?

For a reversible closed comparison let $V$ be signed visits per equilibrium fraction solving $\pi_*(I-Q)V=\sigma$ with zero total source. Include the launch visit and fix the constant by zero mean. Use the measured relaxation to set
$$
 c_{\rm mode}=(1-b_3)/12,\qquad H=(4/k)c_{\rm mode} V,\qquad k=\pi/4.
$$
Then $\langle g_3,H\rangle_{\pi_*}=\sigma(g_3)/(3k)$ exactly by reversibility. This fixes the scalar gain uniquely in that class for a nonzero projection and the specified generator and action units. Boundary terms must be kept if the catalogue is stopped. In the reflected limit $c_{\rm mode}\sim1/m$, and on the radial ladder $c_{\rm mode}\sim\theta^2/16$.

For the [exact radial secant flux](../survival/FLUX.md), the unheld step instead needs $c_{\rm flux}=\theta\tan(\theta/2)/8$ to get unit mass per crossing. Multiply both rates by the same attempt probability if adding holds. At four intervals $c_{\rm flux}/c_{\rm mode}=3\pi/8$. Directly, $F=(-2,0,2)$, each edge has conductance $(1-b_3)/4$ and the exact visit gain is $(1-b_3)/2$. The ideal matched gains are .163102 by edge flux and .138445 by projected mode. The ratio $c_{\rm mode}/c_{\rm flux}$ rises to .995719 at 24 intervals. A finite calibration must name which comparison sets it.

**Finite catalogue control.** On the separate 256-word killed panel, extra killing changes the leading survival factor from .002510 to .002353 at order 29 while the conditioned transition is unchanged within $2\times10^{-11}$. But the clock cosine with its ground mode is only .636. For centred $f=g_3-\pi_*g_3$ set $b=\langle f,Qf\rangle/\langle f,f\rangle$, $R=Qf-bf$. The projected response has an additional term $\langle H,R\rangle/(1-b)$. For $(\delta_{\rm centre}-\delta_+)/2$ the exact finite matrix check gives .372705 against .212207 without that term. A single decay rate fails to calibrate the full finite panel. The 65,536-word direct tickets and the finite conditioned chain are different experiments.

This gain uses the measured exchange action as the reference. The [modular comparison](../clockmatch/README.md) still needs an independent identification of static clock temperature and proper time, plus evidence that this action per comparison is the physical source for the same spatial ruler.

From RER run
~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk
.venv/bin/python -B -Werror -m "$m.rates"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_rates"
~~~
