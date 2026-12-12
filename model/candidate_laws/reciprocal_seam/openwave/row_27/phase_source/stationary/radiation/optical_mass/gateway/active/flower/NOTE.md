# A matched-work test of inward motion

**A fixed source operation predicts an inward inverse-square impulse on two bearings. Equal outgoing work does not fix its strength.** Keeping the same receiver, charge contrast and number of booked swaps, changing where the source writes the field changes the asymptotic horizontal impulse by a factor of **3.496**.

[A finite energy budget](budget/NOTE.md) bounds the duration of a fixed emission rate even with reabsorption. [The light test](light/NOTE.md) gives all four signs on one mixture. [An early hand comparison](light/calibration/NOTE.md) distinguishes two such mixtures at equal work and leading impulse.

[Stock paths](word.py) · [Comparison](response.py) · [Readings](readings.json) · [Tests](test_flower.py) · [Horizontal proof](AXIS.md) · [30° proof](DIAGONAL.md) · [Source rate](RATE.md)

## What A and B compare

A changes a blue hand to a red hand of identical charge. B samples a gateway of one uniformly drawn address of its 121-site marker, lets the marker translate for one comparison and records the centre in face pitches. Positive means away from A. The lag $n$ counts paired c6 records between the two operations. Repeat on blank copies for each lag, keeping both exits, the [same inventory and reset](../NOTE.md), and the common $3\pi/2$ exchange of the [inverse one-lap contact](../mixed/NOTE.md). Both ends draw independently among three gateways. One addresses the marked colour and the other two use spare blue.

Sum the mean red-minus-blue displacements $X_n$ over lags. Equivalently this is the [response at zero source rate](RATE.md) when A can emit on each of its preceding records and B acts once. A uniform draw of just one lag divides the answer by the window length. Take the plane and zero-rate limits first, then all positive lags at fixed separation, then increasing separation. The readings are calculated ensemble expectations on the regular chart.

## One coherent pulse on seven faces

The [point contact](../ASYMPTOTICS.md) has a singular all-age contribution at triangular stiffness $\lambda=8$. With $H$ the triangular Laplacian, the smallest nonzero rotation-symmetric integer pattern supported on the centre and nearest neighbours that vanishes on that entire level is, up to sign and integer multiplication,
$$
 f=(8I-H)\delta_0=2\delta_0+\sum_{e\sim 0}\delta_e .
$$
Indeed weights $(a,b)$ give multiplier $a+(6-\lambda)b$, so $a=2b$. This is a chosen experimental filter. Use $f$ at B and compare $g=f$ with $g=2\delta_0$ at A. A random choice among faces would discard the interference.

The [native word](word.py) uses the [existing splitter, order exchange and colour pulses](../../native.py). Pause field propagation during the booked operation. The inner boundary has six vertices. The perimeter of all seven faces together has eighteen **different** vertices. The gateway joins $L$ on the first to $R$ on the second. Prepare a colour at $L$ and lowers at every other boundary vertex, including $R$. Endpoint transpositions borrow stocks from the same reservoir and restore intermediate owners. The choice of path is independent of the red or blue label. The code checks both translated reservoir parities, the three choices of gateway, both logical orders and every colour basis vector.

For an oriented boundary with cyclic edges $e_0,\ldots,e_{k-1}$ starting at its gateway vertex, exchange first on $e_{k-1}$, then on $e_0,\ldots,e_{k-2}$, then on $e_{k-3},\ldots,e_0$. When the root holds the colour, the first swap sends it against the final edge, the forward run meets it at the penultimate edge, and the reverse run carries it home. Choose the cyclic ordering for the desired signed write. All other swaps on that boundary exchange identical lowers. In the opposite order the whole boundary has zero write.

Apply the two words with opposite orientations. Writing $\partial$ for the signed boundary and $u$ for the seven-face indicator, the two branch writes in the code's convention are $4\partial\delta_0$ and $-4\partial u$. Conjugating the central operation by this word leaves relative write $4\partial f$. The common phase cancels even with a nonzero gateway phase. The test checks this with both output orders. The control runs the inner word twice and fills the remaining 24 slots with twelve reversible gateway pairs. Both words use 44 full exchanges before inversion. The auxiliary exchanges and the order reset return the stock layout.

For $h=1/3$, $\kappa=18$, $S=\sin h$, $C=\cos h$ the red excess outgoing field work per enabled draw is
$$
 \Delta W=\frac{16 h S}{2\kappa\cdot3}\|\partial g\|^2=0.3877863073 .
$$
The two-exit derivative norm difference gives $+S$ for this common turn. Both launches have squared boundary norm 24, from $6+18$ unit links or six double links. The work comparison includes the one-in-three addressing probability. It excludes apparatus energy.

## Marker and field calibration

Let $G_n$ be the magnetic response of the [free chart](../ASYMPTOTICS.md) with joint multiplier $M=\widehat f\widehat g$. Thus $G_0=0$, $G_1=-hH(f*g)$ by reflection symmetry. The shaped one-unit blank visibility is
$$
 V_f=\exp\left[-\frac1{72}
 \left\langle(8-\lambda)^2\sqrt{\lambda/(1-\lambda/36)}\right\rangle\right]
 =0.8128883957 ,
$$
where the average is over the dual torus. The directly addressed hand changes its imaginary quadrature by $-S^2 V_f^{16}[1-\cos(16G_n/\kappa)]$ from blue to red at A. The receiver thus slows at nonzero quadrature difference. A single inverse contact also reverses the pilot current relative to a forward contact. This experiment does not establish a joint propagation delay and bearing.

For the fixed real packet $\psi$ and outward unit direction $\hat r$, write
$$
 q_z=\sum_{e}(\hat r\cdot e)\psi_z(\psi_{z-e}-\psi_{z+e}),\qquad
 U=\sum_z q_z(\hat r\cdot z)=1.4323897911 .
$$
Use three positive bond directions and Cartesian dot products in pitches. The translation first moment gives
$$
 X_n=\frac{hCS^2 V_f^{16}}{9\cdot121}
 \sum_z q_z[1-\cos(16G_n(X+z)/\kappa)] .
$$
The [axis](AXIS.md) and [diagonal](DIAGONAL.md) proofs predict $R^2\sum X_n$ with no fitted profile. Reflection cancels transverse motion on these two rays.

| Sender | Horizontal limit | 30° limit | Horizontal per work | 30° per work |
|---|---:|---:|---:|---:|
| Seven faces | $-7.37316\,10^{-5}$ | $-7.07501\,10^{-5}$ | $-1.90135\,10^{-4}$ | $-1.82446\,10^{-4}$ |
| Double centre | $-2.10908\,10^{-5}$ | $-1.83798\,10^{-5}$ | $-5.4388\,10^{-5}$ | $-4.7397\,10^{-5}$ |

## Independent finite-distance calculation

The replay propagates the full cosine through 352 lags. An independent sine Parseval integral evaluates the quadratic response over **all** lags at each address. For $x=i+j/2$, $c=\cos(p/2)$, $\cos\eta=(8-\lambda)/(4c)-c$, let $l,u=(1\mp\sqrt{9-\lambda})^2/4$. Eliminating $\eta$ in the Fourier integral gives the unit sine density
$$
 \rho_{ij}(\omega)=\frac{\lambda}{2\pi^2h}
 \int_{\{0\le p\le\pi,\ l<c^2<\min(1,u)\}}
 \frac{\cos(px)\cos(j\eta)\,dp}{\sqrt{(c^2-l)(u-c^2)}} ,
 \quad \omega=2\arcsin(\sqrt\lambda/6).
$$
Then $\sum G_n^2=(\pi/2)\int (M\rho_{ij})^2\,d\omega$. For the remaining square sum $P$ after lag 352, the error of the quadratic cosine tail is at most $(16/\kappa)^4 P^2/24$ per address. The receipt applies absolute score weights to that bound. Numerical integration error is separate. Increasing Gauss order from 176 to 224 moved the scaled estimates by at most $2.64\,10^{-9}$ by the absolute-weight check. This refinement comparison is a numerical diagnostic.

At $(64,0)$ the two scaled all-age estimates are $-7.31710\,10^{-5}$ and $-2.09125\,10^{-5}$ with cosine bounds $3.35\,10^{-8}$ and $1.18\,10^{-6}$. At $(36,36)$ they are $-7.03506\,10^{-5}$ and $-1.84189\,10^{-5}$ with bounds $4.36\,10^{-8}$ and $1.19\,10^{-6}$. All eight placements retain the inward sign for both preparations.

The experiment resolves a prediction of these particular operations and excludes field work alone as a common strength for the two emitters. A free source rate, the full source's inertia, a reason to select this shape, and a translation from this release impulse to sustained gravitational acceleration remain open.

Run from RER with the Collider checkout alongside it.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
p=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.optical_mass.gateway.active.flower
d=$(printf %s "$p" | tr . /)
python3 -B -W error -m "$p.response" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider "$d"
~~~
