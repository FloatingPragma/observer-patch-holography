# Where the travelling hand can turn

**Observer 3 constrains phase placement as well as loss.** On the
first active write of L0 Latch 202612740, the hand moves from 4 to 3.
With calibrated instantaneous pulses, less than **0.000030 of a turn
period** can be lost or placed after the 3–2 pulse, combined. The
[earlier calculation](../CLOCK.md) fixed the location of the whole
free phase. The new bound allows it to be split across the journey.

[Plan](PLAN.md) · [Forecast](forecast.json) · [Delivered records](records.npz) ·
[Receipts](receipts.json.gz) · [Result](read.json) · [Tests](test_placement.py)

## 2a · The detector and its controls

The first analyser in the earlier experiment has an ambiguity.
A loss of 0.0001 periods increases its plus threshold. With that
same loss, moving 0.01 periods behind 3–2 decreases it below the
original threshold. By continuity there is a placement that hides
this loss from that one setting.

The new analyser was chosen from the earlier delivered calibration
to increase its plus threshold for all three changes. Write $a$
for phase duration between the 3–2 and 3–8 pulses, $b$ for duration
after 3–8, and $d$ for loss, in units of the active period
$\gamma=\pi/(6\ln 3)$. The two 4→3 operations use port 1, which
commutes with this clock. The remaining duration $1-a-b-d$ can go
anywhere before 3–2. All durations and loss are nonnegative.

| Setting at 3 | Predicted plus threshold | Measured interval, rounded out |
| --- | ---: | ---: |
| New triplet ray | 0.2500000004 | 0.25000000 to 0.25000024 |
| Emulate $a=1/31$ | 0.2505351562 | 0.25053501 to 0.25053525 |
| Emulate $b=1/31$ | 0.2505462645 | 0.25054621 to 0.25054646 |
| Emulate $d=(2-\sqrt3)/93$ | 0.2500475583 | 0.25004744 to 0.25004769 |

The three displaced analysers resolve the predicted changes. The
controls rotate the detector while Latch keeps its usual free tick.
At 3 the triplet has weight one half. Projecting the full joint pair
onto each analyser and summing over its partner at 4 independently
reproduces the predictions.

Each of the 88 controlled thresholds probes the same opening.
The [collector](collect.py) calls [clock.scan and clock.execute](../clock.py)
for 22 bisections per setting. Each starts [law.settle](../law.py)
from initialization with the pinned Collider, compares a second legal
order through the full log and digest, audits the journal and checks
all twenty deliveries. The archive holds one shared active tape per
settlement and 1,760 receiver seals. The reader checks every seal and
the unchanged opening words, offers, meters and other settings.
These are controlled numerical thresholds from a supplied sampler.
They do not estimate a population frequency. A complete repeat after
renaming the interval calculation's axis variables gave identical
records and case receipts.

## Why the bound holds between tested placements

Use $\theta=\pi/6$ and the axial projector $P=N_1N_1^T$. Let $R_1$
and $R_2$ be the cumulative port rotations through 3–2 and 3–8,
respectively, recovered from the [delivered opening](../forecast.py).
Put $P_j=R_j^\dagger P R_j$, $s=a+b+d$, and
$z=[P+e^{-i\theta}(I-P)]e_0$. Up to an overall phase the arriving
triplet is

$$
R_2 e^{i\theta bP_2} e^{i\theta aP_1} e^{-i\theta sP} z .
$$

For the normalized [ray](PLAN.md) let $p$ be half the squared
overlap. Expand each exponential as $I-P_j+e^{it}P_j$ with its
own projector and exponent. The amplitude has eight terms
$c_m e^{i\theta m\cdot(a,b,d)}$, with $m=(i-k,j-k,-k)$ for three
binary choices $i,j,k$. The [interval check](predict.py) rebuilds
the pulses from the icosahedral axes using 35 decimal digits and
widens each calibrated angle by $10^{-10}$ radians.

Put $(a,b,d)=s q$ where $q$ lies on the unit simplex. For a
multi-index $\alpha$ of degree $n$, the normalized coefficient is

$$
\frac{1}{2 n!}\Re\sum_{m,l} c_m\overline{c_l}
(i\theta)^n (m-l)^\alpha.
$$

The coefficient of $s^n$ is their weighted average with weights
$\binom{n}{\alpha}q^\alpha$. The interval check bounds all 83
coefficients through degree six from below by the respective floors
0.01649, 0.00209, −0.00076, −0.00049, −0.00001, −0.00001.
Subtracting $I/2$ from each projector changes only overall phase.
The three generator norms then sum to at most $\theta$ along any
such ray. By the product rule the seventh derivative of $p$ is
bounded by $(2\theta)^7/2$, giving a remainder below
$0.00014 s^7$ for $s>0$. Since $s\le1$, the positive quadratic
term covers every adverse term. Hence $p-p(0)\ge0.016s$.

## What this rules out

Add one full bin $2^{-22}$ and $10^{-9}$ numerical allowance to
the baseline upper endpoint. The [reader](score.py) obtains
$s<0.00002985$. With **synchronized static endpoints in flat
space**, a hand that measures proper time during a journey of
coordinate duration $\gamma$ must satisfy
$L/(c\gamma)\le\sqrt{2d-d^2}$. Even this weaker timing bound
requires $L/(c\gamma)<0.00773$, excluding the illustrative $1/93$.

The result relies on one nonnegative clock rate calibration, fixed
instantaneous port kicks and the stated detector response. The
axis commuting with 4→3 leaves timing within that part unresolved.
A clock tied to writes, a shorter chord or different endpoint
synchronization remains possible. This comparison supplies no
positive range, independent proper time or gravity measurement.

## Reproduce

From the repository root with its model dependencies and Node,
run the following. The middle command repeats all full settlements
and checks the existing archive.

~~~sh
p=model.candidate_laws.unison_latch.placement
python -m "$p.predict"
python -m "$p.collect" ../large-defect-collider
python -m "$p.score"
python -m pytest -q model/candidate_laws/unison_latch/placement
~~~
