# Can two components circulate at the same frequency?

**Yes on a seven-face follow-up.** Two signed writes one stop apart produce a circulation of $1/20$ per write on the branch where both changes occur. Reversing their order reverses the circulation. The next receiver confirms the prediction on a reserved contact. With both strict lotteries retained the mean is $1/80$.

**The original ten-face records answer a different question.** All ten frequencies are distinct. Nine appear on one measured seam. Another probe reveals the tenth. The original single launch supplies no evidence for two microscopic polarizations at a fixed momentum.

[Source and transfers](sky_bearing.md) · [Charged probe test](sky_normal.md) · [Input records](sky_modes_tapes.json) · [Temporal reader](sky_modes.py) · [Results](sky_modes.json) · [Independent checks](test_sky_modes.py) · [Finite identities](SkyModes.lean) · [Regular limit](sky_modes_limit.py) · [Numerics](sky_modes_limit.json)

## 2a · What the ten faces reveal

Use release `20261203-electric-seams-v1`, Level 202, run `level202-r13952`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The placement and sign of the first source in each window come from the catalogue. Field histories, unit transfers, second sources and extra detectors are simulated follow-ups. The active faces follow the same oriented electric update. Keep charges fixed after each change and start with zero magnetic change. Each holder records one stop per continuing face comparison. Corresponding stops and copy labels are supplied. This supplies no conversion to seconds.

| Catalogue source | First receiver | Next receiver | Extra source on the wheel |
| --- | ---: | ---: | --- |
| 1358954742 to 1358954748 | 1358954730 | 1358954733 | 1358954728 to 1358954740 |
| 3740017086 to 3740017087 | 3740017061 | 3740017069 | 3740017080 to 3740017083 |

Use the [unit charge transfers](sky_bearing_tapes.json) to identify the signed seam by face incidence $C$ and adjacency $A=6I-C^\mathsf TC$. The source touches one active face. That face touches one hub of degree six. Call its six neighbours the rim. Number the launch face zero and proceed towards the first receiver through face one. Each spoke joins a rim face to the hub. Its positive orientation is positive incidence at the rim face. The two holders compare signs at the common contact. The first receiver uses spokes 1 and 2. Spoke 3 at the next receiver is reserved. In the first window the oriented spoke 3 runs from 1358954733 to 1358954725. In the second it runs from 3740017066 to 3740017069.

On the single-write branch, record increments $\Delta E_n$ of a spoke. The magnetic difference at the first stop is $-a/3$ for the signed source incidence $a$. Thereafter the second-order face recurrence gives

$$
 -9\Delta E_n=b^\mathsf{T} S_n(A)a,\qquad
 S_0=0,\quad S_1=1,\quad S_{n+1}(x)=\frac{12+x}{9}S_n(x)-S_{n-1}(x)
$$

for spoke incidence $b$. The ten polynomials through $S_{10}$ have distinct degrees zero through nine. Thus the first ten recorded changes give ten moments $b^\mathsf{T}A^i a$. The characteristic polynomial from the calibration is

$$
 x(x+2)(x^2-2)(x^2-x-3)(x^4-x^3-11x^2-8x+2).
$$

It has no repeated root. Continue the moments by this polynomial. In either window the ten by ten Hankel matrices, indexed by $i+j$ starting at zero, have ranks **8, 9, 3, 9, 8, 7** on spokes zero through five. Horizontally adjoining the first two gives rank ten. Indeed the eigenvalues give independent columns $(1,\lambda,\ldots,\lambda^9)$ by the Vandermonde identity. Each nonzero coefficient contributes one direction. The zero adjacency eigenvalue contributes magnitude $3/4$ on spoke zero and vanishes on spokes one through three. Its projector is the above polynomial divided by $x$, normalized to one at zero. All six forecasts through five further stops agree. The first twelve readings on spokes 1, 2 and 3 agree with the [earlier signed records](sky_signal_arms.json). Exact rational arithmetic is used. This rank test gives no noise tolerance for data at limited precision.

## A wheel with two angular components

Here the instrument changes. Hold the other three faces fixed, taking the hub and rim alone. Retain the same outer seams, with only the active faces contributing to the update. The seven-face matrix $K=C^\mathsf TC$ has characteristic polynomial

$$
 ((x-5)^2-7)(x-5)^2(x-7)^2(x-8).
$$

For eigenvalue five the hub value is zero. The two circular first harmonics $\cos(j\delta),\sin(j\delta)$ with $\delta=\pi/3$ are orthogonal and each has squared norm three. Thus the projected unit input on face $l$ at face $j$ is $\cos((j-l)\delta)/3$. This is an angular degeneracy of the scalar field. In particular the frequencies here refer to the held wheel.

With $S$ the write shift, define

$$
 L=18I-9(S+S^{-1}),\qquad
 Q(x)=-((x-5)^2-7)(x-7)(x-8)/42 .
$$

On a free face component $L$ reads its $K$ eigenvalue. Each spoke can apply $Q(L)$ to its own increments. Filtered stop $n$ uses increments $n-4$ through $n+4$, so a forecast at a different spoke is separate from predicting a future raw write. The first source acts before the first update, the second before the next. For signed incidence changes $a,b$ at the two sources,

$$
 U_j^n=-\frac{a S_n(1)\cos(j\delta)+b S_{n-1}(1)\cos((j-1)\delta)}{27}.
$$

The common positive frequency is $\theta=\arccos(13/18)$ radians per matched write with $S_n(1)=\sin(n\theta)/\sin\theta$. The real record also has its conjugate. The first holder uses only $U_1,U_2$ at stops five and six. It predicts $U_3=U_2-U_1$ at the next holder and all later filtered values by the frequency. Both agree through filtered stop eleven. With all ten faces open the same two launches give a maximum spare discrepancy $74366/413343$, above $.17$. The filter on ten faces has no such projector interpretation.

For neighbouring spokes the signed determinant
$$
 W=U_j^n U_{j+1}^{n+1}-U_{j+1}^n U_j^{n+1}
   =\frac{ab}{972}
$$
uses $S_n^2-S_{n-1}S_{n+1}=1$ and $\sin^2\delta=3/4$. This discriminates a rotating response from a fixed real spatial profile with a varying overall amplitude. Using $z_j=U_j^n+i(U_j^{n+1}-U_j^n\cos\theta)/\sin\theta$, expand $z_j=R e^{ij\delta}+D e^{-ij\delta}$. Both coefficients belong to the same positive temporal frequency in the $e^{-i\theta t}$ convention. The squared coefficients are positive spectral weights of the projected reading. Their difference is $W/(\sin\theta\sin\delta)$. No particle count is inferred.

### Transfer and independent tests

On the rim, filter the electric readings themselves with $LQ(L)/5$ to remove the static part. Between stops six and ten this gives four separate checks of the quadratic transfer in [the earlier balance](sky_bearing.md). For the projected magnetic values $B_j=3U_j$, one has $E^n=-3C(B^{n+1}-B^n)/5$ on the selected component. On substituting, single-face terms cancel around the ring. The net transfer over the six directed rim links is $6\cdot9W/10=27W/5$.

| Successful writes | $\lvert R\rvert^2$ | $\lvert D\rvert^2$ | Net selected transfer |
| --- | ---: | ---: | ---: |
| Source alone | .00645161 | .00645161 | 0 |
| Both together | .01935484 | .01935484 | 0 |
| Source then second | .02529171 | .00983374 | $1/20$ |
| Second then source | .00983374 | .02529171 | $-1/20$ |

Changing one sign reverses the transfer. Removing both leaves zero. The settled control subtracts $C K^{-1} C^\mathsf{T}e$ from a sharp source change $e$ before the first comparison. This preserves all charges and removes every curl. It gives zero circulation. These controls separate a transient kick from stationary charge. The [separate large-region study](https://github.com/muellerberndt/large-defect-collider/blob/2e2e0afb7b1d4bbb27943a8ee07ee4687d7ca3d8/science/reciprocal_seam_v4/families/quantum_flight/NOTE.md) uses different sources and a joint exchange interval. Its settled-input caution applies here.

The disjoint double and vacancy preparations and second launch time are supplied. Use compensating exterior charges on copies with matching initial fields. The simulation follows field changes, so a common background subtracts. The quadratic comparison refers to those changes. The active writes are the law's own changes. Each independent attempt gives $+3$ or zero in the chosen direction with equal probability. After including the blank and both one-success cases the mean signed determinant is $1/432$ and the mean transfer $1/80$. The orientation is defined relative to the registered source and detector. Reflecting the convention changes the reported sign.

The temporal filter has absolute coefficient sum 18,444, so raw errors up to $10^{-7}$ give at most $.003689$ per filtered increment. At the two reported stops that gives less than $.0012$ determinant error for the ordered pair. An [independent six-spoke calculation](test_sky_modes.py) uses the spatial cosine projector directly on the increments. It costs at most $8/3$ times a raw error and gives the same determinants at all accessible post-launch times. This second check uses all contacts, including the spare.

## 2a and 2b · Two components in a smeared Maxwell test

[Numerical comparison](sky_modes_limit.json) · [Calculator](sky_modes_limit.py) · [Single row and assumptions](sky_signal.md#refining-each-patch-before-increasing-the-number-of-bearings)

This further construction takes the ordered bond directions and charge statistics from the two launches. It changes the spatial continuation and the time separation. The fixed resonance of the seven faces would run to high frequency in rescaled units. The declared regular patches instead have the odd angular current filters $i\cos\alpha/\sqrt\pi,i\sin\alpha/\sqrt\pi$.

The measured incidence and regular continuation give unit dual bonds with product $1/2$. Choose their oriented frame $u=(1,0)$, $v=(1/2,\sqrt3/2)$. For $N^2$ bearings set $R=(mN)^2$ and prepare two rows of $2m$ attempts per bearing in these two directions. In each template the rows continue away from one another. The generator checks every placement through 64 attempts per row, with no holders shared or unintended contacts. Each further outward step increases separation in the respective dual direction beyond the starting sector. Rows of general length can also start a fixed number of cells farther apart without changing the limit. Their span in rescaled units tends to zero at fixed $N$ as $m$ grows. A lag $\tau$ uses the nearest whole number of intervals of size $\sqrt{3/2}/(3R)$.

Compare the signed Gaussian derivative test of the earlier Maxwell construction and its time derivative. Use the outgoing free solution at the second launch. The symmetric time filter acts on this outgoing continuation, with any earlier arguments reconstructed by the free recurrence. It requires access to later records. The earlier source contributes a phase $\exp(-ik\tau)$ and the second contributes one. Thus for $\sin(k\tau)\ne0$ the first angular components have nonzero relative imaginary product at the same positive frequency. The linearly independent real directions are supplied by the two bonds. This phase goes away at fixed frequency when the lag shrinks to zero.

The means in the two channels of one patch have limits

$$
 \frac{3U}{N}(F(\tau)u+v),\qquad
 \frac{3U}{N}F'(\tau)u,\qquad
 F(t)=2\int_0^\infty k^3e^{-k^2}\cos(kt)\,dk .
$$

Here $U$ is the unit coefficient of the earlier [row calculation](sky_signal_train.py). Propagation inserts the cosine in the radial integral and the time derivative costs one power of $k$. The same Gaussian majorant argument applies. $F(0)=1$ and $F'(0)=0$. With independent strict attempts the write variances are $O(1/(mN^2))$ per direction. This keeps the total squared response bounded. The number of attempts is $4mN^2$. Vacuum fluctuations are separate.

To test a signed bulk comparison rather than a norm, take a supplied equal-area sky of midpoint polar cosines and longitudes. For $n=(a,z)$ with $a\in\mathbb R^2$, send the two local axes to the columns of

$$
 R(n)=\begin{pmatrix} I-aa^\mathsf{T}/(1+z)\\ -a^\mathsf{T}\end{pmatrix}.
$$

These columns are orthonormal and transverse to $n$. Their mean is the first two Cartesian columns divided by two. The angular sum is exact for this mean on every midpoint grid with $N\ge3$, since the first two nonconstant azimuthal harmonics average to zero. The south pole is absent on these grids. The Maxwell weight is $1/(2\pi N)$ per patch. The two bulk means therefore have the same formula with $3U/N$ replaced by $D=3U/(4\pi)$ and zero third component.

For unit rescaled lag they are $(.00110595,.00133126,0)$ and $(-.00181091,0,0)$. Their oriented area is $D^2\sqrt3(-F'(1))/2$. It is positive because $\sin k\ge k-k^3/6$ for $k\ge0$ gives $-F'(1)\ge1$ by integrating the two Gaussian moments. The signed area compares the two **means**. It uses both time readings of the same field.

| $N=4$, first template | Unit rescaled lag | One write of separation |
| --- | ---: | ---: |
| $m=1$ | $2.34924\,10^{-6}$ | $1.01176\,10^{-7}$ |
| $m=4$ | $2.40902\,10^{-6}$ | $6.52132\,10^{-9}$ |
| $m=16$ | $2.41071\,10^{-6}$ | $4.07916\,10^{-10}$ |
| $m=32$ | $2.41078\,10^{-6}$ | $1.01982\,10^{-10}$ |
| Limit | $2.41080\,10^{-6}$ | 0 |

The finite check uses the discrete dispersion, a centred time difference on the outgoing field, period $64R+16$ and a truncated low-momentum sum. It is a numerical check. The proof uses the infinite regular continuation. In the second template at $m=32$ the unit-lag area is also $2.41078\,10^{-6}$ to the displayed precision. Simultaneous rows cancel the derivative signal. Reversing the temporal order reverses the limiting area.

The transverse map, available sky coverage, timing and independent preparations are supplied as in the Maxwell construction. The circulating mode and this later comparison provide no measurement that these sky weights occur for a single catalogue event. To make that inference, independent receivers would need the same signed pulse identified across bearings and the predicted time and orientation dependence on the correlated records.

## Replay

From the research checkout run the following.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/sky_modes_tapes.py --rer . --verify
.venv/bin/python -B -m "$m.sky_modes" | cmp - "$d/sky_modes.json"
.venv/bin/python -B -m "$m.sky_modes_limit" | cmp - "$d/sky_modes_limit.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_sky_modes.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/SkyModes.lean")
~~~
