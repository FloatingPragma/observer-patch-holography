# Can the material being weighed generate 23's sign changes?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At each completed update observer 23 switches between receiving and paying. **Two signed energy comparisons can test how often a proposed material generator would give the right sign on its own.** The actual generator may include an arbitrary outside drive. The test requires coherent controls on separate copies, including an operation depending on the time remaining to the reading. A control below shows why this delay matters.

In the microscopic description, measure sign probabilities and energy changes. In the macroscopic description, use elapsed intervals and an independently measured source inventory to predict a release. The shared comparison is an inequality between readings on the same preparation.

[Enclosing intervals](INTERVAL_ACTION.md) · [Earlier phase comparison](../../phase_marks/PARITY_WORK.md) · [A test with a bound on outside coupling](OUTSIDE.md) · [Rational checks](delayed_turn.py)

## What is recorded and what to add

Use [the 28 purchases](COMMON_WINDOW.md#one-question-in-every-preparation) after first clearance of command one, zero route and shift, thresholds 113 and 118. Give 21 and 38 each 40 or 60. Include the original purchase, the five cuts adding a unit at 40 and the simultaneous extra unit at 10 as separate trials. Keep priorities separate.

| Station | Station receipts | Completed ends at 23 | Sign changes $k$ |
|---|---|---|---:|
| 19 | 5 to 10 | 25 to 38 | 13 |
| 19 | 5 to 11 | 25 to 43 | 18 |
| 40 | 4 to 9 | 17 to 36 | 19 |
| 40 | 4 to 10 | 17 to 40 | 23 |

The signs, counts and causal enclosures are in the books. The following measurements are proposed. Take all $k$ gaps of one row on 23's clock. Require reproducible endpoints, access to completed updates and fresh identical copies. Obtain sign error at most $e<1/2$ at each endpoint with one fixed projective measurement. Write $P$ for the projector onto the destination sign within a gap. Its unperturbed probability goes from $p_j\le e$ to $r_j\ge1-e$ in gap $j$, with no requirement of monotonicity.

Use a finite unitary microscopic description with total generator $H(t)$ piecewise continuous, including all controls on the unperturbed trajectory. For each gap choose in advance a **fixed positive semidefinite energy** $A_j$ of the proposed material in the same clock units. Include its physical calibration, support and reference. The remainder $B_j(t)=H(t)-A_j$ is unrestricted. It can include interactions, an outside drive and errors in the split.

## Two signed comparisons

Sample uniformly in elapsed duration over the union of the gaps. An agreed enclosing duration with zero contribution elsewhere also works. Use separate copies for each intervention and each energy reading. Read energy changes from a sham after restoring the instantaneous operators. Require a common positive gain after relative calibration. At a sampled stop apply $\exp(-i\phi R)$ for projector $R$ with $\phi=\pm\pi/2$. Let $J(X,R)$ denote the mean energy change for **negative phase parameter minus positive**, measured for $X$.

1. Use $J_0=J(H,P)$ to normalize the signal.
2. For gap duration $\tau_j$ and elapsed time $0\le t\le\tau_j$ use

```math
 R(t)=e^{iA_j(\tau_j-t)/\hbar}P e^{-iA_j(\tau_j-t)/\hbar},
 \qquad J_1=J(H,R)-J(A_j,R).
```

A sufficient implementation is forward evolution by the proposed material term for the remaining duration, the phase on $P$, then the inverse evolution. Equivalently implement the conjugated phase directly. Calibrate the gates independently. The inverse acts on a laboratory copy. Every past record already shared remains in the history. The test assumes the stated change on the measured system with stray meter and controller contributions bounded. Include timing, sampling and gate errors in the uncertainty.

**What the ratio predicts.** Let $q_j$ be the destination probability if the actual entering preparation were evolved by $A_j$ alone for $\tau_j$. An isolated run would give a direct check. With $J_0>0$,

```math
 1-\frac{J_1}{J_0}=\frac{\sum_j(q_j-p_j)}{\sum_j(r_j-p_j)} .
```

Indeed the difference of changes before averaging is $2i\langle[X,R]\rangle$ in energy units. For constant $P$ and $X=H$ this is twice $\hbar$ times its probability derivative. The derivative of the delayed projector contributes $-i[A_j,R]/\hbar$. Thus $i\langle[B_j,R]\rangle$ is $\hbar$ times the derivative of the expectation of $R(t)$ on the actual path. That expectation starts at $q_j$ and ends at $r_j$. Integrating proves the formula. A different common gain per gap also works if forming each ratio separately and averaging the ratios with weights $r_j-p_j$.

## An action bound with errors

Suppose the ratio on the left is at least $\lambda$ for some $0\le\lambda\le1$. Use a lower confidence limit if necessary. Define

```math
 q=e+\lambda(1-2e),\quad
 c=\sqrt{eq}+\sqrt{(1-e)(1-q)},\quad
 \mathcal A=\sum_j\tau_j\langle A_j\rangle_{\mathrm{entry},j}.
```

Let $f$ be the [sharp one-generator action function](../../phase_marks/RESETS.md#sharp-action-for-a-bounded-number-of-switches). Then

```math
 \frac{\mathcal A}{k\pi\hbar}\ge\frac{f(\arccos c)}{\pi}.
```

| Maximum sign error | Minimum $\lambda$ | Lower bound per gap in units of $\pi\hbar$ | Supporting angle in radians |
|---:|---:|---:|---:|
| 0 | 1 | $1/2$ | $\pi$ |
| 0.01 | 0.75 | 0.188 | 2.61 |
| 0.01 | 0.90 | 0.270 | 2.75 |
| 0.001 | 0.95 | 0.356 | 2.89 |
| 0.0001 | 0.99 | 0.436 | 3.03 |

**Proof.** Take the equal-weight direct sum of purified entering vectors with generator blocks $\tau_j A_j$ over a unit interval. The mean generator is $\mathcal A/k$. Its entering and final probabilities on the direct sum of destination projectors are the averages $\bar p,\bar q$ of $p_j,q_j$. The contrast implies $\bar q\ge (1-\lambda)\bar p+\lambda(1-e)$. By Cauchy–Schwarz the absolute overlap is at most $\sqrt{\bar p\bar q}+\sqrt{(1-\bar p)(1-\bar q)}$. This is the cosine of the difference of the angles $\arcsin\sqrt{\bar q}$ and $\arcsin\sqrt{\bar p}$. The difference is smallest at the lower limit for $\bar q$ and $\bar p=e$. Indeed for $u=(1-\lambda)p+\lambda(1-e)$, concavity gives $u(1-u)\ge(1-\lambda)^2 p(1-p)$, so the difference cannot increase with $p$. Apply the one-generator bound. The [checker](delayed_turn.py) evaluates the support inequalities with rational enclosures.

The function is sharp for these sign and contrast constraints allowing a different material generator in each gap. In the destination basis take entering, isolated final and actual final rays with positive square-root amplitudes for probabilities $e,q,1-e$. Choose the two-level generator attaining $f$ for the first pair of rays. Choose a total rotation taking the entering ray to the actual final ray and put the difference in $B_j$. Switching the destination sign makes the end ray the next entering ray. This control supplies no material placement or gravity measurement.

## A control where the ordinary contrast misses the difference

Set $\hbar=1$. Starting at the positive pole of Pauli $Z$, ask for the negative pole after $\tau=\pi/2$. Use Pauli $X$ and take

```math
 H=2I+X,\qquad A=2I+X+\sqrt3 Z,\qquad B=-\sqrt3 Z .
```

The full motion flips with certainty. The material generator is positive semidefinite and returns to the initial ray. An ordinary turn on the destination has $J(B,P)=0$ because $B$ commutes with $P$. The delayed test gives $J_1=J_0$, hence zero inferred contribution to the probability change. Indeed $i\langle[B,R(t)]\rangle=3(1-\cos(4t))\sin(2t)/4$ integrates to one. When $A=H$ the delayed difference vanishes. The ordinary test measures the immediate current correctly in both cases. It cannot generally predict what the material alone would do over the remaining interval.

## From the measurements to the gravity test

The bound concerns **entry energies multiplied by durations**. The actual instantaneous energy may change during the gap. A sufficient comparison under the [static geometry and interior balance hypotheses](INTERVAL_ACTION.md#from-a-local-reading-to-a-source-bound) uses a stationary support for each gap. Establish independently that its material density budget covers the actual entering energy of $A_j$, in matched local units. Require this budget throughout the gap at a lapse at least that of 23. Then the density integral over each active region covers the corresponding entry energy times duration. The stationary slices used for different gaps are disjoint up to their endpoints. Check that they all lie inside the surveyed source and between the station receipts.

Writing $V_i$ for the station's elapsed interval, this gives $M V_i/(G F_i)\ge\mathcal A$. In the release test replace the earlier block constant plus its margin by $k f(\arccos c)/\pi$. For example, with $e=0.01$ and $\lambda\ge0.90$ the 19 interval from 5 to 10 requires $M V_{19}/(G F_{19}\pi\hbar)>3.51$. Keep the survey, independent $G$, source identification, support pressures and both releases separate from this calibration. The work contrast alone establishes none of them.

Run `python3 -IBS delayed_turn.py` here.
