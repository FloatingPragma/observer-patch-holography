# Is the triplet turning like a spatial vector?

**A transverse measurement fits a rotation of 15 degrees. A third
direction breaks that fit.** Observer 1 uses the next ready answer
of a sign arriving from 0. The sign survives the measurement.
Both homes count the same numbers of questions and ticks in the
two arms. The same sign crosses the same contact at the same cost.

[Native comparison](vector.py) · [Matched ticks](COINCIDENCE.md) ·
[Surviving sign](../CARRIED_CURRENT.md) · [Upper hand](SPLIT.md)

## 2a · The axis and the question

Supply the real triplet frame of the [port rule](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
Take $g$ along port 1, the 0–1 contact. Put $a=(0,0,1)$ and
$b=g\times a$. These three real vectors are orthonormal. Define
the two circular polarizations

$$
u_+=(a-i b)/\sqrt2,\qquad u_-=(a+i b)/\sqrt2 .
$$

Transform these rays to score coordinates using
[Duet's frame](../../candidate.py). The verifier checks that $g$
is the score-zero ray up to phase and both circular rays have
score one. This construction fixes their relative phases without
assuming a particular basis in the degenerate score-one plane.
An independent identification of the port axis with a spatial
bearing remains open.

On the full L0 sphere give home 0 a double ($s=+1$) or a vacancy
($s=-1$). Use singles elsewhere, reserve 4 everywhere and blank
seams. Give all other hands the upper ray $e_4$. Use three pairs
$(v,w)$ of rays at 0. Calibrate on $(u_-,u_+)$ for the double.
Test $(g,u_+)$ and $(g,u_-)$, then reverse the sign. In each
comparison supply $(v+i^k w)/\sqrt2$ on separate copies for
$k=0,1,2,3$.

1. Ask twice on 0–1 at the setting that holds the sign at 0.
   Require one ready and one wait at **each** home. Let $j$ be
   the number of joint approvals. At $j=0$ the two ticks fall on
   different questions. At $j=1$ they coincide. Sum both possible
   orders in each group.
2. Require an approved move 0→1 and an approved hold at 1 on
   1–2. The move leaves 3.5 at each end. The new single's work
   and phase answers play no role. The checker sums all 15 branches
   and verifies the same arriving ray on every positive branch.
3. Ask again on 1–2. Read the probability $p_k(j)$ of ready at 1,
   before any action. Count either response at 2.

The addresses and settings are supplied. Before the last question
home 0 has two ticks in three questions, 1 has three in four and
2 has one in one. Each group has probability .01283678 on the
transverse inputs and .01330265 on either longitudinal comparison.
These are calculated conditional experiments. There are no sample
counts.

## 1 · What a real rotation would predict

Form $Z_j=p_0(j)-p_2(j)+i[p_3(j)-p_1(j)]$ and $R=Z_1/Z_0$.
At the first two questions each input ray receives one ready and
one wait filter. Both commute with the port-1 turn. Only $j=1$
adds that turn. Its eigenphases on $(g,u_+,u_-)$ are
$(0,s\pi/6,0)$ since the triplet generator projects onto $u_+$.
The departure uses the same axis. All filters through readiness
for the 1–2 hold are diagonal on this basis. The selected weights
are therefore independent of $k$ and $j$ within each pair.

The nonaxial hold mixes the ground and transverse components. The
last readiness effect then has a nonzero cross term. By linearity
the four probabilities have form $d+2\operatorname{Re}(i^k z_j)$,
so $Z_j=4z_j$. The unknown response of the common detector cancels
in $R$, leaving the phase of $w$ relative to $v$ from the one
extra turn.

For a real rotation through $\alpha$ about $g$, these phases on
$(g,u_+,u_-)$ are $(0,\alpha,-\alpha)$ up to a common phase.
The transverse reading fixes $2\alpha$ modulo $2\pi$. Use the
principal half-angle, $\alpha=\pi/12$ for the double. Reverse it
for the vacancy. In the control replace **only** the approved
holder turn in step 1 by this real rotation. The partner action,
transfer, 1–2 analyser, admission filters and all prices stay fixed.
The choice of half-angle branch cannot affect the prediction
$R(g,u_+)R(g,u_-)=1$.

| Pair | $\lvert Z_0\rvert$ | Duet $\arg R$ | Real rotation $\arg R$ |
| --- | ---: | ---: | ---: |
| $u_-,u_+$ | .002222 | $s\pi/6$ | $s\pi/6$ |
| $g,u_+$ | .023736 | $s\pi/6$ | $s\pi/12$ |
| $g,u_-$ | .009066 | $0$ | $-s\pi/12$ |

On the transverse plane the two actions differ only by a common
phase $e^{is\pi/12}$. Every transverse ready probability agrees
within $10^{-12}$. With $g,u_+$, a double, $j=1$ and $k=0$,
observer 1 reads .826721 against .829815 in the control. The
longitudinal phase sum is $s\pi/6$ against zero.

If each ready probability is known within $10^{-4}$, each complex
contrast has error at most $\delta=2\sqrt2\,10^{-4}$. Since
$|Z_0|=|Z_1|$ in each case, the phase sum has error bounded by
$2\arcsin(\delta/.02373)+2\arcsin(\delta/.00906)<.087$ radians.
This comparison uses the zero sum for every real angle. It needs
no precision assumption on the transverse angle fit.

The exclusion concerns a pure real vector rotation about the
supplied axis. A rotation with an extra phase on the transverse
plane fits exactly. The observations leave the spatial interpretation
of the [bearings](../frames/CHART.md), the torque on a physical
source and the angular momentum of the excitation open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.vector
~~~
