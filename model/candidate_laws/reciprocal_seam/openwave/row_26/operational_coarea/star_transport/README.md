# Can the neutral angular probe move as one body?

Four charged stocks released into a uniform background of vacancies have a preparation with **more than 96% probability of connected occupancy at every free exposure**. The same internal line can re-form at an adjacent center. The two orientations first do so at different orders of the release. On the regular two-dimensional extension the prepared lower orientation has an inward response to both source signs at all 17 tested radii, after subtracting its uniform electric response. Selecting the upper orientation reverses it. The unselected pair cancels.

The selection matters for gravity. [The vacancy ground comparison](GROUND.md) finds a dipolar ground triplet on the ten-owner tree. Opening its boundary raises the mean energy above the threshold for disconnection. On a uniform periodic honeycomb the zero-momentum low band has zero projected dipole.

[Design](DESIGN.md) · [Release observations](measurements.json) · [Signed source and incident chart](../../../experiments/star_source/chart.py) · [Lean bounds](StarTransport.lean)

## What the observers compare

Use the [material booking](../../free_attraction/dipole/release.py) on the homogeneous continuation of the local trivalent law. The three positive colours form the antisymmetric colour singlet. A weak lower carries charge −3, in electric thirds, so their total charge is zero. Every other stock is a vacancy, or an upper single in the control. Each end of a bond reports its stock and the signed electric change. The observers pool the four positions at readout, without measuring contiguity en route. A stricter comparison projects onto the original internal preparation and its electric strings at the receiving star. This requires coherent preparation and return analysis. It is a computed probability on commissioned copies.

In the material exposure units of the [ten-owner instrument](../../free_attraction/dipole/README.md), the generator is

$$
 H=\sum_{e=ab}\left[(1-S_e)/2+8(n_a-n_b)^2\right]+\sum_e f_e^2/18 .
$$

The exchange \(S_e\) changes the outward integer flux by the change of charge at that end. The blank is balanced. In a star's canonical strings only its three internal edges carry flux. The optical drives are parked and all material edges are active. Free exposure means evolution under this commissioned generator without further control. The regular plane, its spatial steps and this dwell do not establish an observer’s proper radius or clock in three dimensions.

## The line that leaves and the body that persists

At a center with ordered tips 1, 2, 3 use the four possible locations of the weak lower. Order the spectator colours by that same list with the weak slot removed. The angular vectors are
\(u=(0,0,1,1)/\sqrt2\) and \(v=(0,-2,-1,1)/\sqrt6\).
For a bare packet \(\psi\) in this plane the internal energy including the six ordinary boundary contacts in a vacancy medium is \(E=487/9\). The outgoing part \(L=(H-E)\psi\) has squared norm \(3/2\). Each of the six boundary exchanges has amplitude magnitude \(1/2\) and a distinct destination. From every such report the moved edge and parent star are unique. Reversing the exchange recovers the original electric record. This argument applies to superpositions of translated stars. There is no exact eigenstate confined to those supports. The generator compressed to those supports does not move the center, so a phase depending only on its position has zero energy curvature there.

Use the lower variational line on the two-dimensional space spanned by \(\psi,L\). The independently computed energy on the normalized outgoing vector exceeds \(E\) by \(g=442/27\). The launch and the residual of the full uncompressed evolution are

$$
 \phi=\frac{\psi-\lambda L}{\sqrt{Z}},\quad
 \lambda=\frac{2}{g+\sqrt{g^2+6}},\quad Z=1+\tfrac32\lambda^2,\quad
 E_\phi=E-\tfrac32\lambda,\quad
 \|(H-E_\phi)\phi\|^2=\frac{2210}{729}\frac{3\lambda^2}{2Z}.
$$

[The exact action](carrier.py) checks both orientations and their sum. The energy is 54.01999 and the residual norm is 0.12919 rounded up. This is a prepared packet, with a measured error from being stationary.

Let \(P\) include **all** connected four-stock supports, including paths, and let \(Q=1-P\). A disconnected support has at most two occupied bonds, so at least eight mismatches cost 64. The exchange and electric terms are positive. Every connected support has six outward moves and any disconnected output has at most two connected parents. The exact census grows every connected set containing a root on each of the two sublattices, 28 per root. Among their 336 exits, 192 have one parent and 144 have two. Cauchy–Schwarz gives \(\|QHP\|\le\sqrt3\). The inverse exchange fixes the unique colour sign and electric input for each parent.

For \(\phi_t=\exp(-itH)\phi\) write \(q=\|Q\phi_t\|\). Conservation of the residual norm and the lower bound on \(QHQ\) give
\((89/9)q\le(64-E_\phi)q\le\|(H-E_\phi)\phi\|+\sqrt3\).
Thus \(1-q^2>0.96\). For the bare star the same proof gives \(1-q^2>0.91\). These bounds hold with the external source off. They describe a terminal reading on a fresh copy at any chosen exposure. They give no probability of remaining connected under continuous monitoring. The upper medium lacks this mismatch gap.

## Can the receiver recover the same packet?

Take the adjacent center across bond 1 and order its first tip back toward the launch center. With both electric strings restored to the target dressing, the first nonzero moments \(\langle\psi'|H^n|\psi\rangle\) are

| Bare orientation | First order | Vacancy | Upper |
| --- | ---: | ---: | ---: |
| \(u\) | 7 | \(1/64\) | \(1/64\) |
| \(v\) | 11 | \(-48481/1536\) | \(-1985/1536\) |

Occupancy alone permits six moves. Their signed amplitudes cancel at the specified receiver. The [integer recurrence](carrier.py) keeps every winding and all electric increments. It omits an intermediate position only when the minimum total number of remaining hops over all assignments exceeds the steps left. An [independent check](test_transport.py) propagates all six explicitly labelled colour orders from opposite ends and recovers the sixth and seventh moments for \(u\) without that pruning.

Since \(\phi=(1+\lambda E-\lambda H)\psi/\sqrt Z\), replacing both packets by the vacancy preparations advances the first nonzero moment from \(n\) to \(n-2\) and multiplies it by \(\lambda^2/Z\). Consequently the same packet can be detected a step away at short positive exposures. Its leading probability is the squared new moment times \(t^{2(n-2)}/((n-2)!)^2\). This establishes free recovery after displacement. It gives no ballistic dispersion law. A same-label recovery across the shared edge reverses that edge’s direction in the receiving frame, and hence reverses the corresponding projected dipole in the original frame.

## What the source changes

On a matched blank, let \(X\) be the centroid of the four charged stocks and \(D\) their charge dipole. A phase impulse gives the energy Hessian \(K\) in the two coordinates of each. For a real prepared density \(\rho\) and a diagonal added electric work \(W\), let \(Y=(X,D)\). The two measurements use the same exchange parities,

$$
 K=-\sum_{ij}\rho_{ji}H_{ij}\Delta Y_{ij}\Delta Y_{ij}^{T},\qquad
 \delta\ddot Y=\sum_{ij}\rho_{ji}H_{ij}\Delta Y_{ij}\Delta W_{ij}.
$$

Here \(\Delta Y_{ij}=Y_i-Y_j\). The second equality is the double commutator relative to a blank at the **same orientation**. All added exterior edges with one unoccupied amplitude drop out of this difference. On the upper-medium tree's doublet of index 4, opening the outer edges gives squared leakage \(1.3496004\), since each occupied tip has two distinct charged exits. The zero-source centroid acceleration has extreme projections \(\pm0.0179301\) in edge units. [The opening check](response.py) verifies the cancellation of that drift against a matched blank. The difference alone does not establish steady free motion.

Use \(B=(I,-K_{XD}K_{DD}^{-1})\). The readout \(B\delta\ddot Y\) rejects a uniform electric slope by calibration. For the vacancy preparation define \(\beta=\lambda/(2Z)\). The raw centroid curvature is \(3\beta h^2/16\) per axis with bond length \(h\). Only the six one-hop moves join amplitudes with different centroids. Each contributes its displacement tensor with the weak-occupation probability of its tip. The code checks this reduction against the full occupied-amplitude calculation.

Take incident work per charge \(kx+a(x^2-y^2)\) with \(\sigma=\operatorname{sign}k=\operatorname{sign}a\) and \(|a|h\ll|k|\). For the lower member selected by the linear splitting the probability of a weak lower at tip \(i\) in the bare angular vector is \((1+\sigma\cos\theta_i)/3\). The first tip has angle \(\theta\) to the inward direction. The [unit-circle calculation](angular.py) verifies both signs for every angle. To leading order,

$$
 B\delta\ddot Y=\frac{\beta h^3 |a|}{52}
 (33+6\sigma\cos3\theta,\ 6\sigma\sin3\theta),\qquad
 (BKB^T)_{xx}=\frac{\beta h^2}{208}(37+2\sigma\cos3\theta).
$$

When the bond points inward, the two calibrated accelerations are in ratio \(9/13\) and the corresponding phase curvatures in ratio \(35/39\). The material distinguishes the two charge orientations.

For the regular logarithmic source with \(h=1/\sqrt3\), \(|k|\sim\sqrt3/(6\pi r)\) and \(a\sim k/(2r)\), the sign-averaged leading coefficient of \(r^2\) times the inward acceleration is \(33\beta/(13\cdot144\pi)=0.00016949685\). This prediction uses the two-dimensional incident asymptotic. The direct test uses all nine computed edge differences of the regular source, including terms beyond the harmonic approximation. At \(r=256\) the raw centroid differences are \(-8.995\cdot10^{-7}\) and \(+9.076\cdot10^{-7}\). The corrected readings are \(+2.591\cdot10^{-9}\) and \(+2.582\cdot10^{-9}\). Numerical values are computed in double precision. The two quadrature orders of the incident chart give a convergence check, with no rigorous error enclosure claimed.

An electromagnetic polarization selected by the preparation accounts for this inverse-square response. Assigning it to ordinary gravitational mass would require a source-independent choice of the moving object, a measured or forced population of its line and common calibrated response across the controls. The gravity and galaxy criteria receive no mass or strength from this experiment.

## Replay

From the research repository run

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.star_transport
python -B -m "$pkg.response"
python -B -m "$pkg.angular"
python -B -m "$pkg.ground"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/star_transport
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/star_transport/StarTransport.lean
~~~

The Lean file checks the scalar implications from the stated operator bounds. The spectral and symmetry arguments are given here and in the ground comparison. Python supplies the exact combinatorics, symbolic angular calculation and numerical observer readings. Integer counts and rational moments compare exactly. The replay allows relative differences of \(2\cdot10^{-7}\) or absolute differences of \(10^{-13}\) in the eight-significant-digit floating-point tables.
