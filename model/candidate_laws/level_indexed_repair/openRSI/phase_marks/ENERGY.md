# Can one saved grant power the measured changes at U?

**2a · OW-03 and OW-30 calibration · Level-indexed repair v0.1.** On the [two directly probed openings](../../experiments/collective_current/phase_transport/half_rate/independent_time/TRANSFER_PRICE.md) U records different binary sequences at the same work price. Consider the proposal that one saved grant gives mean excitation energy $\epsilon=\pi\alpha/T$, with action unit $\alpha$ and period T from the [one-grant calibration](../../experiments/collective_current/phase_transport/half_rate/independent_time/LATE_CAPTURE.md). Suppose both payers sample the **same passive detector** at a common fraction of T. At least one of the two preparations must then have
$$
 \boxed{\frac{E T}{\alpha}\ \ge\ \pi+\frac14.}
$$
Here E is mean energy above the ground of the proposed autonomous quantum evolution. This exceeds the proposed price by more than 7.95%. There is no bound on the number of levels, no choice of a fundamental frequency and no exclusion of higher harmonics. The estimate need not be optimal.

## Five decisive readings

At the trap Y measure the cost of the first issue on a separate copy. Release the untouched preparation. U records 1 when C joins the intake with the named payer and 0 otherwise. Count payments from P and S separately. Only the first three marks on A and first two on B are needed for the mean bound.

| Opening | Cost on probe | $P_5$ | $S_5$ | $P_6$ | $S_6$ |
|---|---:|---:|---:|---:|---:|
| 1 occupied, A | 1 | 1 | 1 | 0 | 0 |
| 2 occupied, B | 1 | 0 | 1 | 0 | 1 |
| Either vacancy | 2 | 1 | 0 | 1 | 0 |

The [replay](energy.py) reads the [first archive](../../experiments/collective_current/phase_transport/half_rate/independent_time/caught_signal.json.gz) and [second archive](../../experiments/collective_current/phase_transport/half_rate/independent_time/second_start.json.gz). It checks the four arms at each of six mountings, two on the complete Level 5 sphere and four on the bounded Level 202 panels. For each mounting the P and S books through their sixth payments to U and the exterior path for the fifth interval agree in all four arms. The table stops at the sixth pair. The [next pair on Level 5](../../experiments/collective_current/phase_transport/half_rate/independent_time/TRANSFER_PRICE.md) already cautions against extrapolating a period indefinitely.

Use U's proper interval T from $P_5$ to $P_6$ and let $S_5$ fall a fraction s of the way through it, $0<s<1$. These durations are hypotheses. Matching the payer books alone cannot establish them. Take the five bits as deterministic predictions under the corresponding preparations. A single sample from an unknown outcome law would not establish this.

## An inequality for a passive reading

For each preparation allow its own time-independent Hamiltonian bounded below. Include all energy of any degrees of freedom used as the clock. Use one binary effect at all sample times on that preparation. Allow passive sampling on separate identically prepared copies. A sequential test needs the same predicted marginals as these passive samples. A payer that drives the system, a detector that selects a different question at S or a measurement that changes later probabilities can escape this test.

Write X for the nonnegative excitation energy in units of $\alpha/T$, with spectral probability measure from the preparation, and $f(t)=\langle e^{-itX}\rangle$ for dimensionless elapsed time t. This is the overlap of a purification with its evolution on the measured system. Opposite certain readings require $f(t)=0$ because the corresponding vectors lie in orthogonal eigenspaces of the same effect. This applies to mixed preparations too. Hence, for $g=1-s$,
$$
 f_A(g)=f_A(1)=0,\qquad f_B(s)=0 .
$$

The [Margolus–Levitin speed limit](https://arxiv.org/abs/quant-ph/9710043) uses one such zero. We need a remainder for the other comparison. For $c=1/3$ and $x\ge0$,
$$
 x\ \ge\ \tfrac\pi2(1-\cos x)-\sin x+c(1-\cos 2x).
$$
Subtract the right side. The difference vanishes at 0 and $\pi$. On $(0,\pi)$ its derivative divided by $\sin x$ is
$$
 \cot(x/2)-\pi/2-4c\cos x.
$$
As x increases this changes sign once, from positive to negative. Indeed set $y=\cot(x/2)$ and compare
$$
 h(y)=y+\tfrac43\frac{1-y^2}{1+y^2}
$$
with $\pi/2$. For $0\le y\le1$, $h(y)\le4/3+y-4y^2/3\le73/48<\pi/2$. For $y\ge1$ the derivative $1-16y/[3(1+y^2)^2]$ increases from $-1/3$ to 1 and $h(1)=1$. Thus h crosses $\pi/2$ just once as y decreases from infinity to zero.
 On $[\pi,2\pi]$ the derivative $1+\cos x-(\pi/2+4c\cos x)\sin x$ is nonnegative. Each further turn adds $2\pi$ to the difference.

Let $m=\max(\langle X_A\rangle,\langle X_B\rangle)$. The zero at 1 gives $|f_A(2g)|\le m|2g-1|$ by $|e^{ix}-1|\le |x|$. Average the scalar inequality at $gX_A$ and $sX_B$, keeping the remainder on A. This yields
$$
 m(g+c|2g-1|)\ge\pi/2+c,\qquad m s\ge\pi/2 .
$$
For $g\le1/2$ the first coefficient is at most $1/2$. For $g>1/2$ add $1+2c$ times the second inequality to the first. The coefficient of m becomes $1+c$, so $m\ge\pi+c/(1+c)$ as claimed.

**Different S dates.** Use $g=1-s_A$ and replace s in the second inequality by $s_B$. If each preparation has $ET/\alpha\le\pi$, the first branch is impossible and the second requires
$$
 s_B-s_A\ \ge\ \frac{c}{(1+2c)\pi}=\frac{1}{5\pi}>0.0636 .
$$
This is a signed prediction for U. A difference of the opposite sign only strengthens the exclusion. The dimensionless argument uses each preparation's own T if the energy bound is stated separately on those units.

For an [exterior comparison](../../experiments/collective_current/phase_transport/half_rate/independent_time/OUTER_PAYERS.md#time-the-signal-from-outside), sum oriented passage durations from U's $P_5$ to U's $S_5$, including delivery. Work in U's units after conversion. If there are n corresponding terms and a common T, their signed changes from A to B must sum to at least $T/(5\pi)$. At least one oriented change must reach $T/(5n\pi)$. Compare each passage on the two releases. A chain of matching records with repeatable durations would close the timing premise without measuring the unknown value of s.

**Imperfect readings.** Suppose on every specified mark the error probability is at most e. Then $|f|\le\eta=2\sqrt e$ on the three comparisons by splitting the overlap with the effect and its complement and applying Cauchy–Schwarz. Put $K=\pi/2+1$. Subtract $(K+c)\eta$ and $K\eta$ respectively from the two right sides. The extra $c\eta$ accounts for $f_A(1)$. With a common s and $e\le10^{-4}$ both branches still force $m>\pi+0.14$. This is a proposed detector tolerance. No probability tolerance is inferred from the six repetitions.

## A separate bound on the spectral width

If $S_6$ has the same fractional position as $S_5$, the last bit of A also gives $f_A(1+s)=0$. The spectral support occupied by A must span at least $3\pi$ in the same dimensionless units. To see this, suppose it fits in an interval of width less than $3\pi$ and center that interval at zero, writing y for the shifted energies. The three zeros persist. Hence
$$
 \langle\cos y\rangle=\langle\cos y\cos(sy)\rangle
 =\langle\sin y\sin(sy)\rangle=0.
$$
For $|y|<3\pi/2$, the product $\cos y[\cos(sy)-\cos(s\pi/2)]$ is positive except at $|y|=\pi/2$. Indeed $3s\pi/2<2\pi-s\pi/2$. Its mean vanishes, forcing all weight to those two points, where $\sin y\sin(sy)>0$. This contradiction uses no ground-energy identification.

## Two controls and the next comparison

* **More energy, same detector.** Take $s=1/2$. Use four Fourier modes of energies $0,\pi,2\pi,3\pi$ in the chosen units, initially equally weighted. Half-period evolution cycles through four orthogonal vectors. Assign the outcome 1 to the first two and 0 to the other two. This attains the width bound with mean $3\pi/2$. On a second sector use energies $0,2\pi$ with equal weights and assign the alternating outcomes 0 and 1. Their direct sum uses a single fixed effect. It reproduces both words over the window.
* **One grant, payer selects the question.** On A superpose energies $\pi/2,3\pi/2$ equally with zero relative phase. At P test for the initial vector. At S test for that vector advanced by s. The relative phase left by the test is the same at P and S in each period, giving 1100. On B use a stationary level at $\pi$ with the P effect zero and S effect one. Include a ground level at zero, which can give 1010 on vacancies. Both occupied means are $\pi$. A payer-dependent question defeats the orthogonality argument across payers.

The comparison calls for an independent record of the S fraction on both releases, and an unchanged detector on copies sampled without payer information or intervening disturbance. Establish separately whether the saving on the local task bounds the **whole** mean excitation energy and whether the fitted action converts it to unitary phase. A saving of one grant alone measures neither. This excludes a joint calibration under stated premises. It leaves the microscopic mechanism and benchmark grades open.

Run **python3 -IBS energy.py** for the archived readings, the two controls and the rational margins.
