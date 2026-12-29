# What can observer 2181 learn by asking a second question? [OW-12] [OW-13]

**One aperture reading gives exactly the same 36 probabilities for a native orbital guide, the spatial triplet and a proposed fundamental colour triplet. A second reading separates them.** On source axis 0, select “no” at axis 1 and then ask about axis 2. The fraction of *all* enrolled trials in which both conditions hold is **4/25** on the paid guide. Sharp quantum measurements on the two specified triplets predict **0.0611** and **0.4189** respectively. These predictions require a calibrated instrument on an identified carrier. [Observer counts](readings.json) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=successive-colour-axes)

### Two gates on the same flight

Use the twelve source poles of the [Level 3 guide](../../../../experiments/particle_identification/matter/spin/turn_aperture/README.md) in six antipodal pairs. A single grant emits one flight. A vacant gate catches it. On the next opening, give one grant to every gate in the selected set. Only the one that already caught the flight can pay onward. A second set of gates applies the same test to that continuing event. Observer 2181 reads a passing payment from 1826 before its closing payment from 2182, or just the closing payment. Independent copies test either first answer. This experiment uses the direct orbital guide, with the same routes on every preparation.

For a question about axis $j$, open $j$ and one of the other five axes. For the complementary question open the other four. Use each helper axis equally and renew it independently for a different question. Both ends of every antipodal source pair gave the same counts, including the blanks and shutter controls. The experimenter supplied the guides, enrollment and switches. Bilateral tickets determine what passed. [Plan](PLAN.md) · [Acquisition](acquire.py) · [Books](continuing.json.gz) · [Independent reader](read.py)

| Selected source and gates | Fraction of all trials |
|---|---:|
| Single question on the source axis / another axis | 1 / 1⁄5 |
| Source 0, yes on 1, then yes on 2 | 1/25 |
| Source 0, no on 1, then yes on 2 | 4/25 |
| Sum of the no-on-1, yes-on-$k$ fractions over $k=2,3,4,5$ | 16/25 |

### A prediction independent of the choice of quantum axes

Suppose all six preparations are density matrices $\rho_i$ on one quantum system of dimension $d\le3$, and the apertures have fixed effects $E_j$ there. The calibrated probabilities are 1 on the diagonal and 1/5 elsewhere. Certainty implies $E_i\ge\operatorname{supp}\rho_i\ge\rho_i$, with the support understood as a projector. For $S=\sum_i\rho_i$,
$$
12=\operatorname{tr}(S\sum_j E_j)\ \ge\ \operatorname{tr}S^2\ \ge\ 36/d.
$$
Equality forces $d=3$, $S=2I$ and $E_i=\rho_i=P_i$, rank-one projectors. Thus one dimension bound plus the first readings already forces sharp effects and a tight frame. A state-update rule is a further test.

* **Even an arbitrary quantum YES update fails on this complete aperture apparatus.** Every Kraus operator for an outcome whose effect is $|j\rangle\langle j|$ has the form $|v_r\rangle\langle j|$. Conditional on YES, the output state of a fixed instrument is independent of the input. At the native gate, after YES on axis 1, a fresh axis-0 aperture passes **1** of source 0 and **1/5** of source 1. These are measurements with the same settings on the two preparations. A source record or other memory accessible to the later device lies outside the hypothesized three-dimensional channel.
* **A negative answer tests coherence within a plane.** For a Lüders update the joint no-then-yes probability on three distinct axes is $6/25-2\operatorname{Re}\operatorname{tr}(P_iP_jP_k)$. On the face $(0,1,2)$ the triple product is $+1/(5\sqrt5)$ for spatial vertex rays and has the opposite sign for the conjugated colour chart. On $(0,1,4)$ the signs are interchanged. The product is invariant under individual ray phases. For *any* complex tight frame with the above calibration, summing it over the four other axes gives zero since $\sum_k P_k=2I$. Thus the four joint probabilities must sum to **24/25**, against **16/25** on the guide. Keeping the original helper on an immediate repeat makes the native reading perfectly repeatable. Renewing it exposes the helper's role. [Exact frame checks](charts.py) · [Bargmann invariants](https://arxiv.org/abs/2109.10006)
* **One copy carries at least six distinguishable alternatives.** Starting from the same caught flight, open all first gates and release the six second-gate pairs in turn. Send a clock payment between openings. The slot of 1826’s sole payment in 2181’s own book identifies every source axis, in both scan orders. For an ensemble encoded only in a $d$-dimensional system, the success probability of a fixed six-answer measurement on equally likely inputs is at most $d/6$, since $\sum_i\operatorname{tr}(M_i\rho_i)\le\sum_i\operatorname{tr}M_i=d$. The complete route and apparatus therefore carry enough information to distinguish six alternatives. This bound concerns the entire accessible preparation. It assigns no internal dimension to a particle.

### Which cell turn would test colour?

The [installed-representation audit](../representation/README.md) shows that $R,C$ act on the spatial triplet, whereas a fundamental implementing the colour automorphism would carry $R',C$ in the calibrated real chart, with $\phi$ replaced by $1-\phi$ in $R'$. For the *unchanged* physical settings and the old $z$ herald, the two mixed correlations become $-(1-\phi)/4$. The absolute four-setting sum is **$(7-\sqrt5)/4\simeq1.191$**. The previous **2.309** is the prediction for the spatial matrices.

There is a corrected colour program using the same proper-turn generators. Herald on $y$ at 13, ask about $x$ at both other stations, and use $CR'y$ at 5 and $R'x$ at 9 for the second settings (rightmost turn first). A calibrated fundamental determinant predicts correlations $(-1,-\phi/4,-\phi/4,1/2)$. On the earlier continuing orbital books, select 13’s actual slot 1 before the other choices. Exchange raw slot labels 1 and 2 and correspondingly exchange the two source weights. The reread gives $(-1,-\phi/4,-\phi/4,-\phi/2)$ and both local negative-outcome rates agree with the coherent calculation. This is a reanalysis of a declared ensemble, not a new fundamental measurement. An independently identified, phase-sensitive matter instrument must decide the reserved reading. [Exact settings and record reanalysis](charts.py)

Run `python3 -IBS read.py` and `python3 -IBS charts.py` here. Run `python3 -IB acquire.py` in the reference-law environment to repeat the 1,029 final windows and 26 six-step scans.
