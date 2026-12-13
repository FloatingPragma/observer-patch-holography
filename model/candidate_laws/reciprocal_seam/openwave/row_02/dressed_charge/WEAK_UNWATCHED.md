# Can the lower charged line cross a continuously open contact?

**Yes. Its first nonzero amplitude is fourth order in the exposure.** The charged line can reach the other chamber without any intermediate tests. At unit exposure with bridge strength 1/500 of each internal edge, the success probability exceeds $10^{-20}$. This is a conservative lower bound on the specified simulator. It makes no claim that a counter resolves that small probability.

[Integer certificate](weak_unwatched.py) · [Independent quadrature and symmetry tests](test_weak_unwatched.py) · [Prepare and measure the same columns](WEAK_REVISIT.md)

## A release with only terminal flags

Keep [the same A and B charts, inventories, difference rail, charged column and neutral wedge](WEAK_REVISIT.md#bookings-and-input). The booking at 79044661257994 is on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On these replicas A = 1553752664 and B = 1553752667 compare equal neutral dimer exposures. Keep other gateways, field advances, pricing and repairs parked. Retain the signed write on A8–B10. There is only one external link, so fixing the initial flux and the charges fixes the flux change at every intermediate inventory by conservation. The full swap $S$ reverses its own write. Its square is identity.

Open all sixty internal exchanges and the external one together with
$$
 H=H_0+\gamma(I-S)/2,\qquad H_0=K_A+K_B.
$$
This constant release is the supplied experiment. No intermediate aperture selection, turn or field reset occurs. The two terminal flags ask if A in the charged column and B in the blank, $x$, have become A in the blank and B in the charged column, $y$, with the agreed write. Both columns have $H_0$ price $E=K_c+K_b$. Each chamber evolves even between bridge interactions.

## An exact test at arbitrary algebraic exposure

Write $f(s)=a^\top e^{-isK_4}v$ for the single-chamber amplitude in the [two-visit identity](WEAK_REVISIT.md#why-the-paired-amplitude-factors). The contraction gives
$$
 \langle y|S|x\rangle=0,\qquad
 \langle y|S e^{-isH_0} S|x\rangle=2 f(s)^2/3 .
$$
Here $f(0)=0$ and $f'(0)=-iD$, $D=a^\top K_4v$. The integer calculation below gives $.00707<D^2<.00710$. Consequently the first three moments of $H$ between the columns vanish. At order four the only surviving word after removing the scalar shift is $SH_0^2S$. In all other words an end $H_0$ acts by $E$, adjacent swaps cancel or a lower moment occurs. Differentiating twice gives $4D^2/3$ for that word. Hence
$$
 \langle y|e^{-itH}|x\rangle=\gamma^2 D^2t^4/72+O(t^5).
$$
A model confined to these two flags with a constant direct hop would have linear amplitude or no transfer. The unmeasured intermediate configurations are essential.

For nonzero algebraic $\gamma$ the finite Hamiltonian and both preparations have algebraic entries. Spectral projectors at distinct eigenvalues are polynomials in the Hamiltonian with algebraic coefficients. The fourth moment shows that the resulting exponential sum has a nonzero coefficient. As in the [spectral argument for the monitored line](WEAK_LIVE.md#exact-transfer-certificate), Lindemann–Weierstrass therefore excludes exact cancellation at every nonzero algebraic exposure, including equal-gain unit exposure. This argument supplies no lower bound uniform in time.

## A quantitative bound without diagonalizing the two chambers together

At time one remove the scalar shifts and expand in the fixed contact strength. The first-order integral vanishes. The two ordered bridge times at separation $s$ have measure $(1-s)ds$. Thus the second-order term up to a common phase is $-\gamma^2 I$ with
$$
 I=\frac16\int_0^1(1-s)e^{iEs}f(s)^2\,ds .
$$
Iterate the unitary Duhamel formula twice and leave the last propagator exact. Three ordered integrations have volume $1/6$ and each interaction has norm $\gamma/2$ for positive gain. The omitted amplitude is at most $\gamma^3/48$.

1. Repeat the [integer congruence](WEAK_INVENTORY.md#count-the-whole-spectrum-near-the-threshold) on the positive L–D symmetry block. Round the lifted second eigenvector at scale $2^{44}$. Its relative residual at twice-price 8.93949335104 is below $10^{-10}$. Every other eigenvalue is separated by more than .018. After normalization the rank-one projector error is below $10^{-10}/.018$. Summing sixty rotated projectors and dividing by fifteen gives the four-dimensional projector with error below $2.23\cdot10^{-8}$.
2. Apply this rational projector to the two-hole difference preparation and normalize. The approximate squared norm lies between .0031650 and .0031652 before normalization. The radical $\sqrt5$ used in the input and blank is rounded down at fifteen decimal places. The integer coefficients and vector sizes bound each extra vector error by $10^{-12}$. Normalizing the packet costs at most twice the vector error divided by its approximate norm. This keeps the error in $f$ below $9\cdot10^{-7}$, since restricting a slot is contractive. The same bound times 30 applies to $D$. The squared slope on the approximate columns is .0070833444 to ten places.
3. Compute integer moments $a^\top(2K_4)^n v$ on common unnormalized numerators. The square of the amplitude needs only the squared norms in the denominator. The binomial convolution is the moment sequence of $2K_4\otimes I+I\otimes2K_4$. Shift by twice 7.2336787 and divide by two. This centre differs from $E$ by less than $10^{-8}$. Integrate each Taylor term using $\int_0^1(1-s)s^n ds=1/[(n+1)(n+2)]$. The centred generator has norm below 53. Unitarity bounds the integrated remainder by $53^{193}/193!<10^{-16}$.
4. The rational sum has imaginary part between .0000678 and .0000679. Allow $3\cdot10^{-7}$ for all errors above, using $|f|\le1$ and the weight integral $1/12$. The amplitude at $\gamma=1/500$ is at least $\gamma^2(.0000675)-\gamma^3/48=31/(3\cdot10^{11})$. Squaring proves the stated probability bound. Independent Gaussian quadrature gives $I\simeq-.000010145+.000067824i$.

## Which signal arrived?

The two independent [mouth symmetries](WEAK_HOPPING.md#which-amplitude-moves) also apply to this lower angular four. The test checks the five rotations and five reflections of each mouth directly. Two binary lifts of a proper turn give the same slot permutation. Reflections require the antipode. Each local intertwiner space has dimension one. Therefore the successful transfer factors through a local map at A and another at B. With an independent blank B's charged output cannot convey an arbitrary private qubit from A. The result establishes passage between these energy and charge flags. It leaves particle identity and the absolute rest energy open.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_unwatched"
python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_weak_unwatched"
~~~
