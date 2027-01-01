# What can B record at a saturated section?

**2a and 2b · OW-26.** Keep the same four readers and all their doors. Give B the midpoint section in the O,U,B,W work tetrahedron. Its volume and B's area agree across the [controlled drives](README.md). B's three-door entropy rises above the reference on the 148 sweeps. The rise persists when U and W share their last doors. **Neither reading can saturate a common bound at the reference if that experiment is admitted.** This test requires no fitted conversion of area into entropy.

There is a further measurement question. If some calibrated detector does saturate on all the tested shapes, what distinction between doors can it retain? With the two neighbouring records available the answer reduces to three entropies. A classical and a quantum example below satisfy the same condition yet differ on an arm discrimination test. Neither detector is supplied by the repair dynamics.

## Which premise fails?

Use the [fixed-volume implication][lean]. It starts with
$$
 H+\eta A_B\le C(V)
$$
on the admitted variations, with equality at the reference. At fixed $A_B$ and $V$ this requires $H\le H_{\rm ref}$. If the reference has deficit $d$ the prediction is $H-H_{\rm ref}\le d$. A finite higher value gives a lower bound on the deficit whenever that setting is admitted, regardless of the sign or magnitude of $\eta$. A derivative test only needs the bound in a neighbourhood. We check that distinction separately below.

**Records.** A dates each comparison on a receipt from P. Use the last numbered issues before that entrance. At B call the three doors L (to U), E (exit) and R (to W). Write $N$ for the ordered pair of last doors at U and W. These are retrospective reports matched by entrance. A conditional entropy here counts what B adds when those two reports are already available. Its use as an entropy for gravity is a hypothesis.

At each of twelve openings, including both choices of D's neighbour, we read the following. The [measurement replay](calibration.py) counts the groups again with D's last door added. It checks the same conditional distributions there. The [native check](control.py) matches the complete funded books and every grant boundary under both processing orders.

| Setting | $a$ | $c$ | $H(B)$ in nats | $H(B\mid N)$ in nats |
|---|---:|---:|---:|---:|
| Reference | 3 | 8/3 | 1.075416 | 0.876502 |
| Four sweeps | 8/3 | 3 | 1.075416 | 0.876502 |
| Nine sweeps | 31/9 | 7/3 | 1.071541 | 0.871587 |
| 148 sweeps | 127/45 | 17/6 | 1.075797 | 0.876993 |

The 148 sweeps give 540 direct triples and 1,620 U,W pairs in 9,900 entrances. Thus $\Delta=3/55$ and $64 A_B^2=3\Delta$ as at the reference. The full work volume satisfies $(6V)^2=\Delta$ and B encloses one eighth. The 148-sweep rise is between **0.000381223 and 0.000381224 nats** for B and between **0.000491472 and 0.000491473** after the neighbours report. These enclosures use rational arithmetic. Counts are exact on the census.

**Arbitrarily close settings.** The [two switch construction](README.md#what-fixes-the-response) gives rational shapes from both sides in the family allowing arbitrarily many sweeps. Each setting costs finite external funding, with no claim of unbounded storage in a particular implementation. The [central triple calculation][tree] here uses the U spare and the path to D as the two exterior doors. Every legal triple has relative weight $(a-2)^X(c-2)^Z$, where $X,Z$ indicate those doors. No mutual payment is allowed. In particular,
$$
 p_{L,E,R}=\Delta((a-1)c,\ ac,\ a(c-1)),\qquad
 (3a-1)(3c-1)=56 .
$$
At the reference $c'=-7/8$ per unit $a$. The largest probability (E) increases with positive derivative while the smallest (R) decreases. Therefore $H(B)'<0$. For the conditional reading the derivative is $2\Delta(1+c')\log(2/3)<0$. Both entropies exceed their reference values at sufficiently close smaller $a$. This excludes local saturation under the stated extension to such variations. It does not assume the physical system must admit changing the drive in this way.

## A finite test for a detector with shared reports

Let the detector at B encode its door by one of three fixed finite probability distributions or density matrices $\rho_L,\rho_E,\rho_R$. For a set of allowed doors $J$ let $S_J$ be the entropy of the equal mixture of its encodings. The detector may have intrinsic noise. Entropy is Shannon for classical outputs and von Neumann for a quantum memory. Keep the encoding independent of the setting and $N$.

On each recorded pair of neighbouring doors the allowed B choices are uniform. Their four sets are E alone, LE, ER and LER. Thus the conditional entropy is
$$
 H_{\rm out\mid N}=\Delta[S_E+2(a-1)S_{LE}+2(c-1)S_{ER}
                         +3(a-1)(c-1)S_{LER}].
$$
This counts the information in the output register, including any noise. Using mutual information with the underlying door would be another test.

At fixed $\Delta$ the last coefficient inside the bracket is $1/\Delta+3-2(a+c)$. The entropy is affine in $(a,c)$. **Equality across the reference, four and nine sweeps holds exactly when**
$$
 S_{LE}=S_{ER}=S_{LER}.
$$
Indeed the two differences of $(a,c)$ are linearly independent, so both affine coefficients vanish. The 148-sweep value must then agree too. This is a prediction for the stronger assumption of equal entropy across those settings, for instance from saturation at all three. Saturation only at the reference requires the weaker one-sided tests above.

**Two surviving answers.** On a separately prepared fair choice of L or R, give the detector output alone to a reader who guesses the side.

* Classical bit. Give one with probability 1 on E and $1/7$ on either arm. The three mixed probabilities are $4/7,4/7,3/7$. Their entropies agree. Best success is $1/2$.
* Pure memory. Let E be orthogonal to both arm vectors and let their absolute overlap be $s$. Both two-door entropies are $\log2$. The three-door entropy is $h(1/3)+(2/3)h((1+s)/2)$, with $h$ the binary entropy in nats. Equality therefore forces a unique $s$ between 0.96657665 and 0.96657666. Best success is $(1+\sqrt{1-s^2})/2$, between 0.62818 and 0.62819. To see this, the gain above chance of an effect guessing L is half its trace against $\rho_L-\rho_R$. The two nonzero eigenvalues are $\pm\sqrt{1-s^2}$, so taking the positive eigenspace is optimal.

These alternatives agree on constancy. An absolute entropy measurement can also distinguish them. The pure example assumes orthogonality of E and a supplied quantum measurement. No claim of a native Born rule follows.

[A sharp test with exit errors](DISCRIMINATION.md) gives absolute entropy bounds for the two families. A noisy classical detector can also match the pure memory's guessing score.

## If the detector output is read alone

There is a rigidity result for equal entropy on an **open interval** of shapes. It also applies to a dense set there by continuity. This statement needs the larger domain, unlike the three-setting conditional result.

Write $M=\sum p_i\rho_i$. Using the displayed probabilities gives
$$
 3M=\rho_L+\rho_E+\rho_R+
 \Delta[a(\rho_L+\rho_E-2\rho_R)+c(-2\rho_L+\rho_E+\rho_R)] .
$$
After putting $x=3a-1$, this is a constant matrix plus a multiple of $x$ and a multiple of $1/x$. Both variable coefficients are traceless. They vanish together exactly when the three encodings are identical.

Restrict to the span of their supports, on which $M$ is positive definite for the physical interval. If either coefficient is nonzero it has a negative eigenvalue. Continuing toward infinity for the first or zero for the second, the interval of positive definiteness therefore has a finite positive endpoint at which $M$ is singular. Only this analytic matrix formula is being continued. No physical settings beyond the stated interval are needed.

The entropy is analytic up to, but excluding, this endpoint. It cannot be constant on any open subinterval. To see why, isolate the eigenvalues tending to zero by a small circular contour around zero. Their sum $b$ is analytic through the endpoint by integrating $z\,\operatorname{tr}(zI-M)^{-1}$ around the circle and dividing by $2\pi i$. The entropy contribution of the remaining eigenvalues is likewise analytic using contours around the positive eigenvalues and $-z\log z$ in the numerator. These claims follow by diagonalizing at each real parameter and expanding the inverse in a uniformly convergent geometric series on the fixed contours near the endpoint.

At inward distance $u$ we have $b\sim C u^m$ for some $C>0$ and positive integer $m$. The small eigenvalues contribute between $-b\log b$ and $-b\log b+b\log(\dim M)$ by normalizing them. Thus their contribution has a leading $-m C u^m\log u$ term. No analytic function can cancel it. Constancy anywhere would extend to the entire positive interval, a contradiction. Hence a fixed finite detector with constant **unconditional** entropy throughout the interval loses all door distinctions.

## Replay and scope

Run `python3 -IBS calibration.py` and `python3 -IBS control.py`. With NumPy and a C compiler, `python3 -IB control.py --native` reruns all 96 controlled releases. The exterior measurement, the chosen drive, the work metric and the choice of entropy must be independently justified before applying the [physical implication][paper]. This result tests the proposed finite premises. It gives no proper volume, entropy-to-stress correspondence or curvature response.

[tree]: ../aperture/README.md#why-the-exterior-works
[lean]: ../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52
[paper]: ../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2518-L2527
