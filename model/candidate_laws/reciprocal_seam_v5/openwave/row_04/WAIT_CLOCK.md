# Three local rates separate exchange, electric phase and waiting

**OW-04 and OW-30 · 2a.** Reuse the [sharp return](../row_30/wave.json)
and the [alternating real launch](../row_30/gap_floor.json).
On a short frequency branch two detectors suffice. Three probabilities
on one background predict three on a second background, then the
[separate path returns](TREE_RETURN.md) test the missing relative sign.
A pair alone has no waiting interval. No absolute energy enters.

[Calculation](wait_clock.py) · [Results](wait_clock.json) ·
[Controls and interval bounds](test_wait_clock.py) ·
[Guide action](../row_30/guide_action.md)

## Two home clocks

**2b.** In the [World guide](../row_30/README.md#which-records-set-the-ruler)
all seven receivers distinguish the twelve names in each of four charts.
Use Level 202 v5 job `20261216-v5-r13952-02`, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The registered appointments locate the follow-up. Use one 5 among
eleven 4s, coherent links, the two chords parked, matched writes A, B, C
including waits and the held exterior of the guide. A trial ends with
a single local charge answer on a fresh simulated copy.

* Ask 1597150790 (seat 6) at count 4 or 7, with the charge sharp there
  at count 1. The first A leaves seat 6 idle.
* Ask 1597150796 (seat 7) at count 4, starting at count 1 with amplitude
  $(-1)^j/\sqrt6$ on seats $2j$, zero elsewhere.

Count 1 is just after the first A. Supply both preparations there,
including the phase reference. The simulation undoes A to prepare the
second launch. This assumes independent calibration of the resulting
profile. Using an unknown inverse gate as its own calibration would
be circular. No subsequent pulse acts. The three returns use these
local writes, without any clock in seconds.

## The inverse

**1 → 2a.** Give an inactive link $\lambda$ times the active electric
coefficient per continuing write, $0\le\lambda\le2$. Keep the
[registered two-order exchange](../../SPEC.md#release-and-detection).
Use $g>0$, $d=(6f+9)|\chi|/2$ for electric background $f=0,-1$,
$w=\sqrt{g^2+d^2}$, $p=g^2(\sin w/w)^2$ and
$\phi=\arg(\cos w+i d\sin w/w)$. Define

$$
\alpha=\phi+(\lambda-1)d,\qquad
\beta=2\phi+(2\lambda-1)d=2\alpha+d .
$$

The three detector probabilities are

$$
x=(1-p)^2,\qquad y=(1-p^2)^2-8p(1-p)^3\cos^2\beta,\qquad
z=\tfrac23 p(1-p)\sin^2\alpha.
$$

For $x$ only two stays can return. For $y$ the only histories are four
stays or a trip to either neighbour and back, by the [tree
argument](TREE_RETURN.md#predict-the-second-return-locally). The next
outward step from either neighbour has detuning $-d$. Write
$a_\pm=\sqrt{1-p}\,e^{-i(g\pm d)\pm i\phi}$ and
$b_+=i\sqrt p\,e^{-i(g+d)}$. The amplitudes are $a_+^4$ and twice
$b_+^2 a_+a_-e^{-4i\lambda d}$. The exponential pays for two waits.
Squaring the sum gives $y$. For $z$ the only initial seats reaching
7 are 6 and 8. One path stays then crosses, the other crosses then
stays. Each magnitude is $\sqrt{p(1-p)/6}$. The active stays give
relative phase $2\phi$. Across links 6 and 7 the opposite price
steps $2d,-2d$ enter B with weights $\lambda,1$, giving another
$2(\lambda-1)d$. The two starting signs subtract the amplitudes.

Recover $p=1-\sqrt{x}$ and take the small positive angles from $z,y$.
Then **$d=\beta-2\alpha$ cancels the unknown waiting rate**. For these
data $p>.49$. On $0<w<\pi/2$ this gives $0<d<1.122$.
Since $\tan w/w$ increases, $\phi\ge d$ and
$0\le\alpha<\pi/2+1.122$. The reflected solution near $\pi-.053$
is outside this range. Thus $\beta=2\alpha+d<\pi/2$ as well.
At fixed $d$, $(1-d^2/w^2)\sin^2 w$ increases strictly from 0 on
$d<w<\pi/2$. Its unique root against $p$ gives
$g=\sqrt{w^2-d^2}$ and $\lambda=1+(\alpha-\phi)/d$.
A zero detuning would leave $\lambda$ invisible.

## Fit once and change the background

| Preparation or control | 790 at 4 | 790 at 7 | 796 at 4 |
|---|---:|---:|---:|
| $f=0$, the three inputs | .250302015 | .073198740 | .000468513 |
| Same prices, only active links pay | .250302015 | .064423744 | .000021575 |
| Same prices, half rate during waits | .250302015 | .067962120 | .000172867 |
| $f=-1$, prediction and independent replay | .250033555 | .063695487 | .000052113 |

The first row gives $g=.7853981634$, $|\chi|=.0092592593$ and
$\lambda=1$ to the digits shown. The three held rates agree within
$10^{-12}$ in computed probabilities. The tests rebuild all twelve
positions at six waiting rates in both backgrounds. The formula
that drops the final $d$ in the [interior gap](../row_30/README.md)
corresponds to $\lambda=1/2$ in this return, distinct from suppressing
every inactive link. A longer frequency branch with $g>5$ and
$\lambda$ near .973 duplicates the three inputs but misses the held
sharp return at 4 by over .0058. The test excludes that alternative.
It does not exhaust all high frequencies.

With absolute rate errors $10^{-7}$, [interval bisection](test_wait_clock.py)
gives errors below .0000021 in $g$, .0000036 in $|\chi|$ and .00063
in $\lambda$. Even at $10^{-5}$ input errors the waiting ratio stays
within .066 of one. These are required detector precisions on calibrated
launches. The guide calculation uses probabilities directly.

The real preparations leave the relative price sign unresolved. Transfer
the short-branch coefficients per matched write to the twelve paths
of [the separate sharp trial](TREE_RETURN.md). Positive sign predicts all
17 existing banks within .001765 without using pair calibration.
The opposite sign misses 15 by more than .0065. For $10^{-7}$ input
error the largest per-link coefficient error, including waits, is below
$.0000036+.00063(1/108+.0000036)$. The tree perturbation bound adds
under .0019 to the sampling allowance .0045. The two banks on the
five-home path cannot distinguish the signs. This comparison checks
the common exposure and price assignment on these preparations.
It neither fixes an overall action scale nor calibrates a rest mass.

## One guide checks another

Transfer the three readings at $f=0$ to the [tenth contact](../row_13/OUTWARD.md)
at 1557806862. The N and P releases there have their own preparation
and four matched writes per sweep. Keep only the hypothesis that each
contact uses the same exchange and electric coefficients per write.
The last link changes squared flux by $\Delta=1,-8$, respectively.
Hence $h=(g\sin r/r)^2$ with $r^2=g^2+(\Delta\chi/2)^2$ predicts the
first outward fraction. The nominal predictions .49999627 and .49976143
agree with the ratios of tagged rates at count 3 within $10^{-7}$.
For input errors up to $10^{-5}$ the [interval check](test_wait_clock.py)
bounds $\max(h,1-h)$ by .50072 and .50111.

There is a second calibration using only the ten homes. On fresh copies
measure the unconditional tagged rates inside and outside, $I_t,O_t$,
at local counts 3 and 7. Write $F_t=O_t/(I_t+O_t)$. The two tagged
orders form closed pairs **during each of these two visits**.
Before the first visit the tenth home holds the companion in every trial.
Thus $F_3=h$. Regardless of the intervening evolution, a mixture of
the two orders just before the next visit has $F_7\le\max(h,1-h)$.
This uses the same contact response at both visits. It requires no
calibration from the twelve-home guide.

More precisely let $s=I_7+O_7$ and let $C$ sum the off-diagonal terms
between the matched tagged orders immediately before 7. All pairs
have the same relative transfer phase within each arm. Any common
spectator phase cancels. Expanding the squared amplitudes bounds
the extra outside probability by $2\sqrt{h(1-h)}|C|$. Thus

$$
\frac{2|C|}{s}\ \ge\ 2\big[F_7-\max(h,1-h)\big].
$$

| Preparation | $F_3$ | $F_7$ | Lower bound using local rates | Lower bound using transferred rates |
|---|---:|---:|---:|---:|
| N | .5000 | .8212 | .360 | .479 |
| P | .4998 | .9204 | .663 | .737 |

Both columns allow .001 absolute error per unconditional tagged rate
plus rounding. For each ratio the worst errors have opposite signs,
so the sum in the denominator stays fixed at the extremum. Copying
the tenth home's positive bit after count 3 removes the excess.
The bounds concern coherence within the qualifying tagged sector.
Spatial binding and the work of opening that contact remain separate.

Run from the repository root

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
.venv/bin/python -B -m "$p.wait_clock"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_wait_clock"
```
