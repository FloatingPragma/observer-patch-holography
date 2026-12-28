# One detector, three preparations, no return trip

**Under the installed transport hypothesis, a common detector asked which of the three gateway inputs was sent must make errors.** At six equally weighted exposures the mean error exceeds **0.624%** on equal arm and input choices. This holds even for a detector designed with full knowledge of the two transport matrices. It requires a restricted input to the detector. Y's ordinary notebook reveals the arm through the final payer.

## A test for X and Y

Use the [two routes between X = 32670726 and Y = 32670751](README.md) as a design for separate trials. X chooses one of the three orthogonal input modes $e_0,e_1,e_7$ with equal probabilities. Choose the arm independently. An input mode must be selectable on **either** arm, distinct from the gateway used for the first payment. For each contact choose the same exposure $t=k/4$ on a trial, with $k$ uniform from 1 through 6. Keep the six physical alignments fixed throughout. The exposure is in installed command units.

Y logs an answer at the receiving event on its own clock, before comparing with X's preparation record. The analyzer can know $k$ and can infer anything from the delivered mode. Give it no other path, timing or input report. Close a calibrated observation window for each enrolled trial and count losses and unresolved outcomes as errors. Repeating with the route disclosed is a control. Ideal arm-specific analyzers can then discriminate their respective orthonormal triples perfectly. With equal unpulsed arm transports a single ideal analyzer suffices when the pulses are off.

**The experiment has yet to be realized.** It requires the sharp inputs, reproducible forward transports on the same excitation, an analyzer receiving only that output, independent assignments and a closed denominator. Both arms paid in the archived joint trials. Their matched tickets determine the two command sequences, and give no evidence of an arm-blind analyzer. A device with access to the payer identity can evade the bound. A high observed error alone would also be consistent with ordinary noise.

## A bound for any common measurement

For one exposure put $l_i=L e_i$ and $r_i=R e_i$ for $i$ in $G=\{0,1,7\}$. Define

$$D=\frac13\sum_{i\in G}\sum_{j\in G,\,j\ne i}|\langle r_j,l_i\rangle|^2.$$

A common perfect analyzer exists exactly when $D=0$. In that case the three spans of the pairs $(l_i,r_i)$ are mutually orthogonal and their projectors suffice. The converse follows from a quantitative result. Let $F_j$ be the positive effects for guesses $j$, with $\sum F_j\le I$. Write $e_L,e_R$ for the respective average errors, for example $e_L=1-\sum_i\langle l_i,F_i l_i\rangle/3$. Then

$$\sqrt D\le\sqrt{e_L}+\sqrt{e_R}.$$

Split each off-diagonal overlap using $F_j$ and $I-F_j$. The sum of squares of the first terms is at most $\sum_{i\ne j}\langle l_i,F_j l_i\rangle\le3e_L$ by Cauchy–Schwarz. For the second terms sum over all $i$ at fixed $j$. Bessel's inequality bounds that sum by $\|(I-F_j)r_j\|^2\le1-\langle r_j,F_j r_j\rangle$. Sum over $j$ and apply the Euclidean triangle inequality. Stacking the six arrays with equal weights proves the same bound on the exposure averages, even if the detector changes with $k$.

## How much can be resolved?

For each convention we minimized over all 15,625 assignments of proper turns. The last two rows restrict to the 273 with equal unpulsed transports. Each entry gives the minimum to within $10^{-6}$. For the six-exposure test, average **before** minimizing.

| Contact convention | $D$ at $1/4$ | Mean $D$ over six exposures |
|---|---:|---:|
| Incident | 0.000157 | 0.024967 |
| Antipodal | 0.001907 | 0.037886 |
| Incident, equal unpulsed | 0.010641 | 0.034356 |
| Antipodal, equal unpulsed | 0.007590 | 0.057586 |

Thus the mean $D$ exceeds 0.02496. Equal arm sampling gives mean error at least $D/4$. Under independent resets and fresh uniform random choices, 480 perfect answers would have probability below 0.05. Alternatively, if an independent calibration establishes right-arm error at most 0.1%, left-arm error must exceed **1.59%** with the same analyzer. Sampling and calibration uncertainty must enter that comparison. These are bounds on the proposed instrument, with no claim of an optimal decoder.

With just the port-0 question at $1/4$, a single effect rejecting both $r_1,r_7$ exactly must annihilate their span. On $l_0$ its miss probability is at least the sum of the two squared overlaps with those vectors. This gives only a small uniform bound, greater than 0.0000038. The six-exposure comparison uses the same three inputs and scores every label.

[Exact interval check](blind.py) starts from the [quarter-pulse enclosures](frames.py). With $S=10^{11}$, a single matrix has operator error at most $b=65/S$. Repeated multiplication with nearest rounding to the same grid propagates an error $a$ to at most $(1+a)(1+b)-1+13/(2S)$. After six powers, six factors in the relative transport give amplitude error at most $u=(1+a)^6-1$. Two off-label terms per input have combined squared-response error at most $2u(2+u)<1.1\cdot10^{-7}$. Run `python3 -IBS blind.py` here.
