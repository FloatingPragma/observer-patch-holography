# Two ways to read the same Hinge pulse

[Plan and revisions](FIELD_PLAN.md) · [Reader](field.py) · [Phase results](field.json) · [Anonymous panels](field_panel.json) · [Modes above the band](FIELD_MODES.md)

**One group measures how a signal has spread. A second group measures two phases.** In one release on a settled sphere, each can pick the corresponding report out of the other's shuffled records. The groups use disjoint sets of homes at the time of the reading. They share the launch, the packet law and the convention for assembling a snapshot. Both recover an interval in pairs of packet exchanges. Calibrating that interval as proper time remains open.

This is the settlement and free packet sector of [Hinge](../README.md), a candidate. The final law remains open. All comparisons below use words received by homes. The chart and geometry of the detector are specified separately from what the data force.

## 2a · Find the spatial coupling without the chart

In two ordinary Level 4 openings, home 1022 receives its own series of sums over three lanes. A controller offers 45 more series in shuffled order, one from every other home within five contacts. It gives the centre, panel membership and correspondence by local triplet number. The [reader](field_panel.py) gets no positions, directions, contact map, settled signs or rotation. It predicts the centre's raw sum four places ahead from eight of its own sums at offsets $-4$ through $+3$ and each other home's present sum. All 53 coefficients are free at the start.

At centre positions 5 through 68 exact row reduction leaves **three free directions** in the fit. Of the 45 other homes, 24 have coefficient zero in every fit, 15 have coefficients that can change and **six have fixed nonzero coefficients**. These six are 966, 969, 981, 984, 996 and 1002 on both openings. Each magnitude is 16. The signs can change. Run the same reader at each of the six. The forced links are reciprocal within this group. The six make a cycle, and reversing individual frames makes every link in the wheel negative. Only then compare to the chart below. All fourteen panels agree.

For each panel the augmented rows at positions 69 through 84 belong to the span of the training rows. Every fit therefore predicts all sixteen further sums, 224 in total. Adding one to any target breaks membership. These are rolling checks using the preceding inputs, not 224 independent trials. Opening 14130163 uses root 0. Opening 14130164 uses root 7 and reversed priority. With negative sixfold votes on the first opening, twelve other homes have fixed nonzero coefficients. The same regression still predicts the sums. None of the thirteen control panels gives the literal chart. A good fit alone would not have distinguished the rules.

## 2a · Why six directions?

Let $A_{ij}$ be the sign of the first word received at $i$ from $j$, zero off links. The positive launch and opposite link signs give $A^T=-A$. Let $M_t$ be the raw sum of three incoming words and $m_t=M_t/3^{t+1}$. At zero use the launch count for $m_0$, recoverable from the first outgoing magnitude divided by three. The [packet step](../law.py) gives $m_1=Am_0/3$ and $m_{t+1}-m_{t-1}=2Am_t/3$ by eliminating the word returned on the same lane. Put $B=A^2+3I$. For the shift E by one packet,

$$
(E^2+E^{-2}-2I/3)m_t=(4/9)Bm_t .
$$

Follow cyclic order around the home, propagate the three side colours across links and unfold two alternating sets of homes. On a regular disk, side zero at $(i,j)$ in the first set meets $(i,j)$ in the second, side one meets $(i+1,j)$ and side two meets $(i,j+1)$. Choose outgoing signs $1,1,(-1)^i$ in the first set. The sixfold product with opposite signs in reverse is positive. Carry the ratio to the measured signs along a tree and check all remaining contacts. Agreement around each face makes the result path independent on the disk. The flat control fails that check. We still apply the reader using its tree.

Write $Xf(i,j)=f(i+1,j)$ and $Yf(i,j)=(-1)^if(i,j+1)$. On the first set $A^2=-(I+X+Y)(I+X+Y)^*$. Since $XY=-YX$, the three pairs in $-B=X+X^*+Y+Y^*+XY^*+YX^*$ anticommute across pairs. Squaring gives six times the identity, the two forward and two backward double shifts and the negatives of the two opposite diagonal shifts. On the homes $(2a,2b)$ also change frame by $(-1)^{a+b}$. Now

$$
B^2=6I-T,\qquad
T f(a,b)=\sum_{v\in\{\pm(1,0),\,\pm(0,1),\,\pm(1,-1)\}} f((a,b)+v).
$$

This identity needs the regular neighbourhood used by the paths, not a regular sphere. Squaring the shift equation and restoring raw units gives

$$
M_{t+4}=12M_{t+2}-102M_t+972M_{t-2}-6561M_{t-4}-16TM_t .
$$

Here the outer six sums include the measured frame changes. The first, second and third powers of $E-9E^{-1}$ on the raw sums give three independent lower-order constraints using $2A$, its square and its cube. This explains the freedom in the panel fits. None can alter a coefficient four links out.

## 2a · Two branches of one field

For the spatial character $k=(k_1,k_2)$ let $s=2(\cos k_1+\cos k_2+\cos(k_1-k_2))$ and $d=\sqrt{6-s}$. Then $B^2$ acts by $d^2$. The mean after $2n$ packets is the Chebyshev polynomial $T_n(I/3+2B/9)$ applied to the launch, since the first even step gives $m_2=(I/3+2B/9)m_0$. Here $T_n(\cos x)=\cos(nx)$.

Take one unit launch at the origin of the first set. The initial contribution of B on the doubled lattice is zero because every two-link neighbour is outside it. Let F be the cosine sum of $m_{2n}$ on the doubled lattice and G that of $Bm_{2n}$, in the specified frames. Splitting the polynomial into even and odd powers of B gives, for $d>0$,

$$
F\pm G/d=T_n(c_\pm),\qquad c_\pm=1/3\pm2d/9 .
$$

At $d=0$ use F alone. The sixfold band edge follows from $s+3=|1+e^{ik_1}+e^{ik_2}|^2$. The eigenvalues of $-A^2$ on the regular lattice lie between zero and six. The [exceptional sector](FIELD_MODES.md) on the sphere has a separate bound.

At $K=(2\pi/3,-2\pi/3)$ the two step cosines are $1,-1/3$. At $(\pi/2,\pi/2)$ they are $7/9,-1/9$. We check F independently at $(0,0),(\pi,0),(2\pi/3,0)$ where $s=6,-2,0$. The finite readings are exact trigonometric sums of a compact response. They do not require a periodic boundary or a plane wave prepared in the simulator.

## 2b · One repair, two readers

The [replay](field_replay.py) uses the [three-region preparation](../THREE_REGIONS.md) on an ordinary tree link away from the original corners. A pilot from each seed gives the signs by the first deliveries. The product at each side over the three rotations gives an invariant opening with the same votes. Reverse one tree link and let the law settle again. That reversal is repaired and adds one count at both ends. Check the counts and signs independently by first deliveries.

| Level | Homes on link | Triplets | Patch radius in links | Homes per patch before splitting |
|---|---|---:|---:|---:|
| 4 | 1022, 1023 | 8 | 14 | 316 |
| 5 | 4095, 4092 | 16 | 22 | 760 |

At each endpoint subtract the corresponding incoming lanes in a rotated comparison region **in that same release**. Rotation cancels the three-count background. The rotated source cannot reach this patch during the test. The step moves at most one link. At an even appointment the two endpoints' launch contributions occupy opposite sets of the honeycomb. Thus each group keeps just its own set, in both the source and comparison regions. The retained addresses are disjoint between groups. The contrast is exactly the unit response used above, including the raw gain. Patches contain the signal plus six links for the longest spatial filter. The calibrated signs, prepared symmetry, grouping by equal ordinals within each station and the even parity are supplied. There is no shared scheduler reading.

**The phase reader.** Use the constant branch at K on that snapshot to divide out the gain, including the raw growth. To get a quadrature apply the inverse signed transfer and reflection twice to the same words. This is a spatial calculation. It needs no earlier snapshot. For $c=\cos\theta$ write the two readings as $x=\cos(n\theta),y=\cos((n-1)\theta)$. Then

$$
\sin(n\theta)=(y-cx)/\sqrt{1-c^2}.
$$

The first moving branch at K selects a unique n among the allowed even appointments. The second moving phase with $c=-1/9$ checks it. Their angles have irrational ratio. Their unit complex numbers belong to $\mathbb Q(\sqrt{-2})$ and $\mathbb Q(\sqrt{-5})$. Equal nonzero integer powers would lie in the intersection $\mathbb Q$, hence equal $1$ or $-1$. Neither number is a root of unity since its sum with its inverse is rational and nonintegral. Under a **common random time with those same phase responses**, the two exact unit fringes fix that time by the [two-frequency theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean). This hypothesis is additional. Mixing consecutive cuts at equal normalized amplitude reduces the squared fringe lengths to $(1+c)/2$ on all forty controls.

**The spatial reader.** This reader uses only lane sums. Apply $54I+27B-B^3$ and take the signed second moment on the doubled lattice with the cosine weight at K. Divide by the zeroth moment. This is a signed sum, with no probability interpretation. The polynomial divided by 108 takes values one and zero at $3,-3$ and has zero derivative at both. Since the gradient of d vanishes at K, the unwanted branch drops out through second order. The Hessian of s there is $H=\left(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\right)$. Hence the Hessian of $c_+$ is $-H/27$. Using $T_n'(1)=n^2$, the negative Hessian of the filtered cosine sum divided by its value gives

$$
\frac{\sum (a,b)^T(a,b)\cos(K\cdot(a,b))\,[(54I+27B-B^3)m]_{a,b}}
{\sum \cos(K\cdot(a,b))\,[(54I+27B-B^3)m]_{a,b}}
=\frac{n^2}{27}H .
$$

Read n from the first diagonal only. The other diagonal, mixed entry and all seven pairs of phase readings in the opposite group are withheld. Replacing the cubic by $3I+B$ retains the endpoint selection up to scale and spoils every measured tensor.

**What matched.** Seeds 14130160 and 14130161 give four literal releases. The first Level 4 opening served as the pilot for the moment test. Shuffle the cuts separately and apply different positive gains. Each reader selects exactly the matching cut in the opposite book in all 96 directed comparisons. The two rotated references and the two directions reuse records. For the flat rule on 14130161, eight of 48 phase checks pass at the first cut. No spatial check or joint match passes. A blank release gives no reference. On raw sums before any regional subtraction, 40 of 40 predictions from the six neighbours agree. Omitting them gives zero correct. Applying the same forecast to the flat control gives zero of 20.

**Resolution.** Hold the calibrated chart and sign bits fixed. For one retained snapshot let R be the absolute value of the exact raw constant reference in the reader, and let the sum of absolute lane errors after subtraction be at most $R/20000$. This sufficient error budget refers to the whole patch. In the induced column norm, B has norm at most six, including a truncated boundary. The inverse raw reflection has norm at most five. Twice-cosine weights have magnitude at most two. The errors on the K numerators before gain division therefore have factors at most 18 for the present and $18\cdot25/9=50$ for the inverse. The recovered pair changes in maximum norm by at most $68/(20000-18)$, below half the smallest separation for $1\le n\le8$, which exceeds $2/5$.

For the spatial reading the zeroth moment before division is $18R$ in magnitude. Its error factor is at most $2(54+27\cdot6+6^3)=864$. The first diagonal adds a factor at most 25 from the patch coordinates. Its ratio error is bounded by $864(25+128/27)/(18\cdot20000-864)<1/9$. This is less than half the smallest spacing. Nearest-value decoding would therefore distinguish these eight candidates. The executable checks exact equality. No claim is made about arbitrarily late aliases or the precision of physical clocks.

## What this says about a field

In coarse edge units take the two primitive directions to have length one and angle 60 degrees. This is the equilateral convention for the inferred ring. Near K write the phase offsets as the dot products of a vector p with those directions. Their quadratic form under H is $3|p|^2/2$. For the branch tending to zero, in radians per packet,

$$
\omega^2=\tfrac14(\arccos c_+)^2=|p|^2/72+O(|p|^3).
$$

This is a gapless, isotropic leading term in a two-dimensional response. It is an expansion of the regular-patch symbol. No clock unit in seconds, continuum of quantum correlations, depth or particle rest mass follows. The two readers share the same evolution. They cannot distinguish transit from waiting at a home or turn the [packet rate bound](README.md#2b--can-the-recovered-packet-counts-run-at-different-rates) into gravitational time dilation.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.field_panel
python -B -m model.candidate_laws.hinge.packet_clock.field_replay
python -B -m pytest -q model/candidate_laws/hinge/packet_clock/test_field.py
~~~

Both programs use the literal one-by-one repair and wave and check against the array implementation. The panel digest hashes successive compact JSON arrays of flattened incoming integers with a newline per triplet. The phase digest concatenates two compact JSON arrays of rows, pilot then actual release, in triplet, home and lane order. All hashes use SHA-256 and UTF-8. These are local OPH replays. The signed question service and Collider runs do not supply these records.
