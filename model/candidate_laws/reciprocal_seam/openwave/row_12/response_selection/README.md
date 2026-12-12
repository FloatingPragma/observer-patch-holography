# When does a weak reading fix the colour charge?

Observers 8 and 9 can send a stock around closed paths and bring every stock and every field reading back to the idle result. A receiver that compares the two routes coherently can nevertheless tell which way a charge travelled. A programme with four free field steps cancels each stock's individual phase. The remaining phase measures their product. In the calibrated comparison a colour gives −1008 radians and the negative weak stock gives +3024 radians. The ratio is −1/3. These are exact phase arguments. A fringe measures them modulo $2\pi$.

**Five settings suffice for a conditional uniqueness test.** Suppose that whenever two mixtures of these settings give identical weak fringe reports, they must also give identical colour fringe reports. With the measured direction of the colour transfer opposite the lower weak transfer, this forces the colour charge to be $+e/3$ among all real possibilities. The test uses no material port pulse. It specifies which information one detector must preserve about the other. Agreement between opposite ends of an electric seam alone does not imply it.

[Route design](DESIGN.md) · [Collider replay](native.mjs) · [Phase calculation](measure.py) · [Exact readings](readings.json) · [Five settings](CHANNEL.md) · [Matched mixtures and bit counts](channel.json) · [Algebra checked in Lean](Selection.lean)

## Which records enter the comparison?

On the complete Level 1 sphere of release `20261203-electric-seams-v1` the enrolled chart has 80 owners, 105 seams and 27 faces. The manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [replay](native.mjs) checks that digest, the input files and the Collider's binary and two electric readers. The archive supplies the geometry. The experiment prepares fresh stocks at 8, 9 and optionally 16, with vacancies along their routes. Each booked full exchange sends one stock into a vacancy. Every excursion finishes at its starting station. The two ends of a seam keep opposite readings. The field receiver compares the differential readings against an equal schedule with all stocks parked.

A programme block runs between two field comparisons. Waiting through four such steps means four scheduled applications of the [declared chart rule](../../../SPEC.md#declared-construction). The counts organize the comparisons. They give no measured transit time. The [two-route phase calculation](../../row_31/loop_phase/README.md) uses c4 with $\kappa=18$, seam-local electric action and a booked exchange represented by its electric translation. A commissioned receiver combines the routed and parked alternatives, leaving their intermediate records unread. Its two binary means, after fixing the sign of quadrature, are $\cos\theta$ and $\sin\theta$ for a complete return. A separate copy verifies the intermediate fields. Copying which route was taken into the interferometer would remove its fringe. The Collider runs the exchanges and the rational field update. The phase and bit predictions require this extra coherent apparatus.

## A route with no self phase

Write $C$ for the oriented face boundaries and $A$ for the diagonal of the face areas. Put $h=1/3$ and $K=2I-h^2CA^{-1}C^\top$. Use the three seam impulses $D,-KD,D$, separated by two free steps. Choose $D$ to be a positive integer multiple of a simple elementary face. Among the 18 eligible faces, minimizing $2\lVert D\rVert_1+\lVert KD\rVert_1$ with integral $KD$ gives face 3, multiplier 18 and 322 traversals before adding approaches. Each impulse is an integer circulation, implementable by closed walks. The increments of the electric readings just after the three impulses are $D,-D,0$ and the final magnetic increment vanishes. The electric increments sum to zero, so the conjugate record also returns. Linearity gives the same cancellation against any common incident field.

For one unit-strength copy starting at each comparison $j$ with signed amplitude $a_j$, the impulse at $j$ is $a_jD-a_{j-1}KD+a_{j-2}D$. The sum of all preceding electric increments is $a_{j-1}D$. The c4 relative phase against idle is the sum of these dot products times $h/(2\kappa)$. With $D\cdot D=1620$ and $D\cdot KD=2016$ this gives

$$
\theta=\frac{3240\sum_j a_ja_{j-1}-2016\sum_j a_j^2}{108}.
$$

One two-step excursion gives $-56q^2/3$ for raw charge $q$. Two lower weak signals together give −672 radians versus −336 summed separately. An additive meter cannot retain this quadratic term. Reversing just the signal against a fixed lower weak reference gives the additive difference, +224 for a colour and −672 for the lower weak signal.

Use three overlapping excursions with multiplicities $(2,4,5)$ for the signal and $(5,4,2)$ for the reference. The corresponding signed amplitudes are the negatives of those vectors times the raw charges $q,r$. Each route alone gives zero. Their joint phase is **$336qr$**. The [polynomial identities](Selection.lean) use integers after clearing denominators and hold over the reals by expansion. With a lower weak reference the phase vanishes for a vacancy or upper weak signal, reverses for a reversed itinerary and doubles to 6048 for two lower weak signals. These controls separate additivity from a response to a stock's own field.

On the four-step programme the signal and reference each require 1,496 exchanges. All 36 complete histories restore every field and stock. Omitting the final impulse leaves five seams with magnitude 378. The two-step check has 30 complete returns and one failed return with magnitude 54. In both checks the exact rational fields agree at every comparison between the Collider and an independent Python implementation. [Signed words and digests](readings.json)

## A test with no pulse calibration

Use a raw charge unit in which a lower weak signal reads −3 and the upper weak signal reads zero. Allow each of the three colour signals the same unknown real charge $c$. The weak bank reports the product of the two weak complex fringes and the colour bank the product of the three colour fringes. On these diagonal returns these products are the block determinants. Each trial uses independent copies within a bank and a common setting across copies. Average the product over trials after withholding the setting. This measures one complex number per bank.

Take zero, one, two or three returns with a lower weak reference and one return with a colour reference. Idle waits match all five schedules at twelve free field comparisons. Write $T=3024$. For the first four settings the reports are

$$
(W_j,L_j)=(z^j,y^j),\qquad
z=\exp(iT),\quad y=\exp(-icT),\quad j=0,1,2,3.
$$

For the fifth, substitute $T'=-Tc/3$ for $T$ in the one-return formula. All of these follow from $336qr$ before inserting the value of $c$.

If the weak mean determines the colour mean for every hidden mixture, the mapping on the convex hull must be affine. Indeed, mixing any two preparations mixes both reports with the same weights. Equivalently, every signed dependence with zero total weight between weak points must hold on the other bank. Splitting its positive and negative parts gives the two mixtures to compare. The first three weak points are noncollinear because $T/(2\pi)$ is irrational. They fix a unique real-affine map $f(w)=a+bw+d\bar w$. Two checks suffice, using these three points to predict the fourth and fifth.

For $j=0,1,2,3$ we require $y^j=a+bz^j+d\bar z^j$. The cubic with roots $1,z,\bar z$ annihilates the right hand sequence, hence $(y-1)(y-z)(y-\bar z)=0$. Thus $f$ is constant one, identity or complex conjugation on the whole plane. Write its exponent on the circle as $s=0,1,-1$ respectively. The held fifth setting must obey the same rule. For integers $n,m$ and $t=T/(2\pi)$ we obtain

$$
(c+s)t=n,\qquad -(c+s)ct=3m,\qquad (ns-3m)t=n^2.
$$

The last equality forces $n=0$ by irrationality, hence $c=-s$. The three possibilities give a zero colour transfer, a transfer in the lower weak direction or one in the opposite direction. The last sign alone selects $c=1$. [Finite algebra](Selection.lean) checks the cubic and the elimination step. The choice of measured banks, mixture argument and irrationality are separate inputs.

### What a finite detector resolves

The [reader](channel.py) runs 25 histories and 104,720 native stock exchanges for each of nine rational couplings. In the changed-law runs only the gain on a colour exchange into a vacancy changes. The phases are computed from the integrated electric readings and checked against the bilinear formula. A real alias, evaluated directly from that formula, agrees with all four lower-reference settings and fails the fifth. Distances below are complex-plane distances between the colour means on paired mixtures whose weak means coincide.

| Raw $c$ | Fourth-setting test | Fifth-setting test | Fourth singular value from simulated counts |
|---:|---:|---:|---:|
| −3 | 0.929253 | 0 | 0.650393 |
| −1 | 0 | 0 | 0.002547 |
| 0 | 0 | 0 | 0.002331 |
| 1/13 | 0.211206 | 0.057587 | 0.205213 |
| 1/2 | 0.944666 | 1.181793 | 0.975791 |
| 1 | 0 | 0 | 0.002869 |
| 2 | 1.722149 | 1.167231 | 1.429394 |
| 3 | 0.929253 | 0.929253 | 1.353453 |
| 13 | 0.204322 | 0.437489 | 0.338513 |
| $1+2\pi/3024$ | 0 | 1.536042 | 1.006817 |

To read a product of $k$ fringes, choose uniformly among the $2^{k-1}$ terms of its real or imaginary expansion and multiply the corresponding signed binary outcomes with the term's sign. The resulting mean gives the chosen quadrature divided by $2^{k-1}$. The simulated bit counts use $2^{22}$ trials per quadrature. For all 200 means together, Hoeffding's bound gives absolute bit error below 0.002248 at 99% simultaneous coverage. The five rows $(1,\Re W,\Im W,\Re L,\Im L)$ have rank at most three if the prediction holds. Rescaling the two banks gives a Frobenius error bound $\sqrt{5(2^2+2^2+4^2+4^2)}$ times the bit error. A fourth singular value above 0.031790 therefore rejects the prediction at that coverage. The counts separate all listed alternatives outside $\{-1,0,1\}$. They cannot resolve arbitrarily close real couplings. [Counts, weights, phases and replay digests](channel.json)

## What forces the relation?

The [gauge theorem](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L404) gives a second conditional test. On the declared material menu the signed $\pi/6$ pulses give conjugate determinants. On that menu a mixture of idle and the lower-reference gate with gate weight $\rho=(1-\cos(\pi/6))/(1-\cos T)$ has the same weak report as a mixture of the two pulse signs with positive weak weight $(1+\rho\sin T/\sin(\pi/6))/2$. Both mixtures are admissible. Equality of colour reports requires $\exp(iT(1-c))=1$, selecting $c=1$ among rationals. The five-setting test avoids a cross-calibration between material and field gates.

Counting Lie directions alone cannot do this. For reduced $c=a/b$, $b>0$, the determinant pair of the four-step gate generates a dense subgroup of $(v^{-a},v^b)$ on the unit circle. Adding the finite signed material pulses gives $12/\gcd(12,b-a)$ components. The material closure supplies $\mathrm{SU}(3)\times\mathrm{SU}(2)$, so the dimension is twelve for every such $c$. For $c=1$ the joint closure is $\mathrm S(\mathrm U(3)\times\mathrm U(2))$ on this code. Admitting the unfiltered two-step self phase as another response gives determinant angles $(-56,-168)$ at $c=1$, adding a second circle and raising the dimension to thirteen. These are closures of the specified coherent operations on a common calibrated code.

[A1 and A2](../../../../../../paper/tex_fragments/PREMISE_BASIS.tex) constrain the declared complete port response and the data accepted for shared interpretation. They do not assert that a single weak determinant measurement retains every distinction another bank could read. In the first matched pair of mixtures even a repeated weak measurement on the same hidden setting separates the second moments by 1.722149. Thus setting erasure and restriction to the two quadratures matter physically. The selected comparison passes on the deployed electric shifts. Its independent necessity for the source has no proof from those axioms or the facing records. This test establishes a conditional normalization and measures the contrast on its own instrument. It supplies neither an independent selection of that instrument by the law nor the constituent and confinement premises of [OW-12](../README.md).

## Reproduction

From the repository root, use the Python environment with NumPy and NetworkX, Node, the matching Collider checkout at `../large-defect-collider` and the release `observations` directory as `ARCHIVE`. The Python commands verify both receipts without writing. The option `--ldc` selects another checkout.

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_12.response_selection
python -B -m "$row.measure" --archive "$ARCHIVE"
python -B -m "$row.channel" --archive "$ARCHIVE"
(cd Lean && lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_12/response_selection/Selection.lean)
~~~
