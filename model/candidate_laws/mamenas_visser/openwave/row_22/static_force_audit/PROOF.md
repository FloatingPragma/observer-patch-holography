# What can a static colour source infer from its return amplitude?

## The transfer premise has a finite experimental test

Let an observer prepare the same stationary charged source and dressing at each holding duration. Suppose a fixed self-adjoint transfer $K$ and a positive preparation $D$ give $W_t=\operatorname{tr}(D K^t)$. Cauchy–Schwarz on $D^{1/2}$ and $K D^{1/2}$ gives
$$
W_0W_2-W_1^2\ \geq\ 0.
$$
This applies to arbitrary mixed preparations, unobserved auxiliary fields and an arbitrary number of energy levels. A mixture of sources can be purified or included as a block. Normalizing each visit by the same scalar $c$ multiplies the determinant by $c^2$ and leaves its sign. The endpoint and normalization must be the same at all three times. A cross-correlation between different input/output dressings has signed spectral weights and does not supply this ground-state premise. A negative determinant falsifies the proposed positive-weight return for those observations and that unit of time. Other blocked times or another detector require their own tests. The finite site and bond Gram identities in the library give the positive direction for nonnegative modal weights. Wilson lattice gauge theory establishes physical positivity for a particular gauge action. [Finite mode identities](../../../../../../Lean/SourceLaw/ReflectionPositivity.lean) · [Lüscher’s transfer-matrix construction](https://doi.org/10.1007/BF01614090)

## The signed background can be measured independently of the probe

Work within triplet zero. A local detector projects two received calibration stocks with $P_\pm=(I\pm S)/2$. At either end two independent tracial stocks give negative probability $1/3$. Each visit separately measures the AA, BB and AB comparisons. The native one-shot booking activates precisely on AB negative unless both like signs are negative. Thus $p=(1/3)(1-1/9)=8/27$. The setting tapes are independent of the probe and the shared orientation, and identical on the two arms of the final interferometer. All signs are retained. [Source projection and booking](measure.py)

At opposite ends, two copies of a tracial entangled pair obey $(S_a\otimes S_b)|\Phi\rangle^{\otimes 2}=|\Phi\rangle^{\otimes 2}$. Their two local SWAP signs must agree. Each individual sign retains its original tracial distribution. Independent remote stocks give independent signs. Fresh independent triplets of comparisons implement either bath on every visit. In a third bath a fair classical coin chooses the entire independent or entangled preparation before each visit. These constructions change the measured joint activation $u=\Pr(A=B=1)$ while leaving the one-end activation $p$ fixed. In general, under these calendar and independence assumptions, any repeated background with the same binary coincidence law is admissible. Its unobserved internal state and the mechanism producing its sign correlations may be arbitrary. The elementary probability bounds give $0\leq u\leq p$ here. Conditional correlations over time require a temporal transfer of their own.

## Native rotations give a positive transfer

Both stations have an identically oriented twelve-port calibration cell. Each visit chooses the same one of its sixty ordered seams uniformly at both stations. Supplied address handoffs present the data register to and return it from that seam. The native zero-charge maximal booking acts on its selected triplet by a real rotation $R$ through the common angle $g$. Its exact inverse belongs to the same menu. For edge $(a,b)$ the inverse is the ordered seam $(-b,-a)$ in the antipodal vector frame, since both the vector sum and the ordered cross product change sign. The program checks the identity on the full six levels for all sixty choices. The comparison arm bypasses the turns on both material registers. A shared coherent switch and final recombination measure $X$ on the path. Its positive probability is $(1+W_t)/2$.

The icosahedral rotations permute the oriented menu. In the three-vector representation its average is $r I$. On a pair, the scalar trace, antisymmetric and symmetric traceless matrices give mutually orthogonal subspaces of dimensions 1, 3 and 5. Under icosahedral rotations these subspaces are irreducible and inequivalent. Their character traces are the spin-zero, spin-one and spin-two rotation traces. Independently, direct summation of the sixty native matrix products matches the three-projector expression to $4\times10^{-14}$. With $c=\cos g$,
$$
r=(1+2c)/3,\qquad r_2=(1+2c+2\cos(2g))/5,\qquad
\mathbb E(R\otimes R)=P_0+rP_1+r_2P_2.
$$
The probabilities of neither endpoint, either specified endpoint, and both endpoints activating are $1-2p+u$, $p-u$ and $u$. The measured mean return operator is
$$
K(u)=\sum_{j=0}^2\lambda_j(u)P_j,\qquad
\lambda_j(u)=1-2p+u+2(p-u)r+u\,(1,r,r_2)_j.
$$
For any positive normalized initial material preparation $D$, including correlations with spectators, its readout is $W_t=\sum_j\operatorname{tr}(DP_j)\lambda_j^t$. A fixed spatial dressing applied to the source changes these three weights. The expression is also invariant under simultaneous terminal-frame changes of source, apparatus and projectors. An autonomous interior temporal field or a feedback loop coupling the setting tape to the probe would introduce a new operator. Here fresh clocks at the two endpoints constitute the full temporal instrument.

The measured rotation gives $r=0.75787633$, $r_2=0.37915196$. All three eigenvalues are positive on the entire allowed segment. Hence $K$ is a positive self-adjoint contraction and $-\log K$ exists. The effective ground decay per service is $-\log\lambda_0(u)$. Trace-colour input measures this eigenvalue exactly. For any source the effective logarithmic increment $-\log(W_{t+1}/W_t)$ lies between the extreme modal rates, since the ratio is a convex combination of the eigenvalues. The affine eigenvalues reach their extrema at $u=0$ or $p$. Consequently
$$
0\le E_0\le -\log[1-2p(1-r)]=0.15487842,\qquad
0\le -\log(W_{t+1}/W_t)\le 0.20328575.
$$
These bounds include any separation dependence of the background coincidence, for any extent of a carrier with the repeated endpoint cartridges. A slope growing over an arbitrarily long interval therefore fails on this instrument. At fixed separation-dependent preparations within a finite window, a bounded change of $u$ or of a source weight can produce apparent energy differences. The comparison with the measured coincidence is essential.

## The same components can manufacture a linear return

A single fresh independent material clock acting just on the first register averages to $hI$, with $h=1-p+pr$. Offering one such additional clock on each of $n$ intervening slots for every holding visit gives $K_{\rm fill}=h^nK(u)$. The logarithmic return of every source now has an extra $-n\log h$. Repeating a slot also increases the cost with both endpoint addresses held fixed. The code sums the native ordered operators and composes them with the two-end transfer before reading either path. The slope of this changed calendar is calibrated by a one-slot interferometer. It involves no adjustable tension. To identify a mechanical potential one still needs a stationary field whose source-induced change in recoverable ground work obeys this composition, a physical clock or energy and distance ruler, and a map to the charged source. The earlier material calorimeter gives actual recoverable trail heat but changes on retracing the route. [Earlier trail calorimeter](../trail_calorimetry/README.md) · [Endpoint work theorem](../../../../../../Lean/Screen/EndpointGroundWork.lean)
