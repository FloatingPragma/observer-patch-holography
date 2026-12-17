# Two sources with the same exchange action and different entropy

**2a · Observable prediction.** Two v5 mixtures match the acceptance rate, B and D populations and mean BD exchange action. An auxiliary pair of comparisons predicts **1.275 extra D detections per thousand attempts** in the second mixture. An independent simulated sample gives **1.260**. The exact probabilities predict 1.263. The control excludes explanations based solely on those matched quantities for this measured register.

[Preparation and replay](README.md) · [Unmarked release](free.py) · [Local reader](quantum.py) · [Interval calculation](certify.py) · [Matched mixtures](held.py) · [Counts](held.json) · [Checks](test_field.py)

## The regional record

Use the [eight recorded homes and fixed exterior](README.md#which-readings-belong-to-the-archive) of v5 Level 202 shot 0. Retain the sharp primary tapes. On each fresh preparation run the three layers per pass without intermediate marks. Just before the final pair of arms at pass $n$, select zero charge on C,A,B,D. The selection probability $g$ can depend on the mixture. Keep the misses. Within the accepted sample, distinguish a single outside BD from one at B or D. The latter two alternatives can interfere. Six different assignments of the outer positive labels remain. The detector does not read which one occurred.

Write $N$ for the conditional BD occupation and $Z$ for B minus D. With $b_i,d_i$ the amplitudes for a common outside assignment, let $X+iY=2\sum_i\overline b_i d_i/g$, including mixture weights in the sum. The regional matrix that summarizes the detector probabilities is
$$
 \rho=(1-N)\oplus\frac12
 \begin{pmatrix}N+Z&X-iY\\ X+iY&N-Z\end{pmatrix}.
$$
The first block has different exterior stock from either occupied alternative. There is no need to observe an amplitude or an exterior label. On separate copies read the populations, then on the occupied branch use the fact that A and C are vacant. Checking that vacancy selects BD without distinguishing B from D. Passive blanks and leakage are retained as zero scores in B minus D.

* Apply BD once, with $U=tI+sS$, $t=(1-i)/2$, $s=(1+i)/2$ and $S$ the swap. The new imbalance is $Z_0=-Y$. In this convention $Y$ is the signed current quadrature. The isolated exchange action is $(\pi/4)(N-X)$.
* Before BD apply AB once or three times. These choices multiply the surviving B amplitude by $t$ or $s$. Missing population can be at A. The two observed imbalances are $Z_1=-(X+Y)/2$ and $Z_3=(X-Y)/2$. No division by a surviving fraction is allowed.
* Hence $X=Z_3-Z_1$, $Y=-Z_1-Z_3$. D's withheld probability after BD alone is $(N-Z_1-Z_3)/2$. [`held_detector`](Journey.lean) checks the last identity. For rates per attempt multiply every term by $g$. For matched $gN$ the forecast of the **change** is half the sum of the two changes in D minus B.

The [phase comparison with a charged neighbour](../propagation/README.md) uses another instrument on the same fork. The [crossing experiment](../crossing/README.md) tests a different remote detector. Neither uses a cosmological clock.

## Which change enters the first law?

For $R=\sqrt{X^2+Y^2+Z^2}$ let $\lambda_\pm=(N\pm R)/2$. The three regional eigenvalues are $1-N,\lambda_+,\lambda_-$. Differentiate their entropy on the positive support. At a fixed reference the coefficients of $(N',X',Y',Z')$ are
$$
 \left(\ln(1-N)-\tfrac12\ln(\lambda_+\lambda_-),\
 -\frac{\ln(\lambda_+/\lambda_-)}{2R}(X,Y,Z)\right).
$$
The continuous limit applies at $R=0$. This is the modular pairing for this conditional regional register. Each primed reading uses the quotient rule, e.g. $N'=((gN)'-Ng')/g$. Including a separate failure symbol gives $h(g)+gS$ with its own derivative. In particular a change in selection can matter.

[Passes 1–8](quantum.json) use the four sharp primary alternatives as inputs. At pass two the fair transfer gives $S'=+.03794995209$ and $(N-X)'=-.22327615417$. At pass four the normalized direction in C,A,B,D order
$$
 (1,-.95540617044,-.99178583730,.94719200775)
$$
keeps conditional $N,X$ fixed but gives $S'=+.14135064682$. The exact vector solves the normalization and two constant-ratio equations with first entry one. Both ratios are constant along the whole admissible line because numerator and denominator are affine in the weights. [Interval results](certificate.json) give a nonsingular system. These trials allow the success probability to vary. The following test removes even that freedom.

## The matched comparison

At pass two use eight preparations. Take C,A,B,D sharp launches and the same four with a single unmarked simultaneous AC and BD pulse before the guide release. This extra pulse is a supplied operation of the same law. The two groups have the same uniform reference by unitarity. The experiment changes weights, without superposing distinct primary tapes.

Let the eight weights be $1/8+\epsilon v_i$. Use $\epsilon=\pm1/10$. Define $v$ by setting the following seven slopes to zero and setting $v_A=1$ for the sharp A launch.

1. The total weight of the sharp group and of each extra-pulse pair CA and BD separately.
2. The acceptance rate $g$, the joint B and D probabilities, and $gX$.

These are linear equations in the eight weights. [The interval solve](held.py) gives determinant about $-2.7069\,10^{-9}$ and
$$
 v\simeq(-.486939,1,-.986823,.473761,-.490320,.490320,-.495916,.495916).
$$
Use the exact system for the equalities. Each component has magnitude below 1.001, so both preparations are positive. [The receipt](held.json) reports rounded values. The selection rate is .03570264028 and $(N,X,Y,Z)$ at the reference is approximately $(.50082907,.00295432,.00295432,-.00082907)$. Only $Y$ changes among these four readings. A 208-bit interval calculation of all 1,680 words verifies $Y'\in(.3537,.3538)$ and $S'<-.002$. The certificate uses analytic two-site blocks. The simulation uses sparse generator exponentials. [Independent checks](test_field.py) compare the constraints, eigenvalue entropies, signs of the analyzers and the withheld probability.

| Reading | Result |
|---|---:|
| Conditional entropy slope per unit $\epsilon$ | −.00208656424 nats |
| Conditional entropy difference $S(+.1)-S(-.1)$ | −.00041800885 nats |
| Conditional D probability difference after BD | +.03537151295 |
| D probability difference per attempt | +.00126285640 |
| Auxiliary sample forecast per attempt | +.00127543136 |
| Withheld D sample per attempt | +.00125969201 |

The samples are six independent multinomial draws, $2^{27}$ attempts per mixture and setting, seed 202612171203. The samples are generated from the same law, so agreement checks the detector construction. It supplies no independent laboratory confirmation. Each of the four signed contributions to the forecast lies in an interval of width one after halving. The direct comparison uses two such terms. Hoeffding's inequality and a union bound give simultaneous error at most $\sqrt{2\ln(4\cdot10^6)/2^{27}}=.000475946$ with failure probability at most $10^{-6}$, assuming independent trials. Both sampled contrasts exclude zero. This bound is for the count prediction. The entropy sign comes from the interval calculation.

## What gravity would have to predict

**2a → 2b.** If this conditional entropy supplies the entire regional variation in the [finite-radius constraint](../returns/README.md#the-finite-radius-constraint), its required weighted stress derivative is $S'/(2\pi)\simeq-.0003320870$ in natural units. At stationarity with Einstein area coefficient $1/(4G)$, the required **fixed-volume** area derivative is $-4GS'\simeq+.008346257\,G$. Reversing the transfer reverses that derivative. If the physical register includes failures with one symbol, multiply both predictions by $g$ for this matched test. These predictions concern the derivative at the reference. They do not assert equality for a finite displacement.

A source constructed solely from BD pulse action and endpoint populations has zero derivative here for *any* gain. A successful source must account for the measured current dependence or identify which other regional contributions cancel it. The controls leave other stress components and other choices of region open. No measurement here assigns proper area, chooses a physical stress tensor, or determines the geometry of the comparison. At fixed volume it is area that varies. A claim of contraction of volume would require a different constraint.
