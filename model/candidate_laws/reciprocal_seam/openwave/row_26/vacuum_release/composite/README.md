# A neutral body with a movable colour shell

**At fixed total load an internal phase switch changes the source energy by exactly 132/365 exchange units. The two outer receivers see exactly the same initial acceleration under both switch positions.** The geometry is the same in both trials. This measures an independent change in energy and tests whether the already present conical field follows it. It gives no mechanism making the conical defect itself respond to added ordinary mass.

For the probe, local exchanges give measurable recoil and **zero** initial acceleration. With the same material amplitudes and a separately minimized electric field for each alternative the lower-energy preparation accelerates **outward**. The difference persists at order inverse range squared. The cold inward signal of [one charged packet](../cone/README.md) therefore needs a prescription for the physical body and its preparation.

[Calibration](samples.json) · [Predictions](readings.json) · [Field calculation](sample.py) · [Response](measure.py) · [Independent checks](test_composite.py)

## What the receivers can compare

Use the same [all-enrolled Level 4 chart, c5 vacuum and developed ruler](../cone/README.md#the-observation) and [common exchange hand](../README.md#what-is-measured-and-what-is-supplied) as for the cone release. The release is 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The archive supplies the wiring. These are commissioned mean predictions. The clock reads exchange exposure. No conversion to proper time is assumed.

At the pole use owner 0 on face 0. At each of faces 9, 43 and 21 use each corner in turn as centre and average the six results. Owners 57, 53 and 228 respectively can collect the terminal positions. Each body has a weak lower (charge −3 in thirds) at its centre and three distinct colour singles (+1 each) on the neighbours in increasing address order. All remaining sites are vacancies in the isolated trial. Thus the three colours are both compensator and members of the body. The net charge is zero and every branch has exactly four occupied owners. There is no external electrode. This differs from the [separated neutral substitutions](../README.md#which-neutral-probes-share-this-reading) and the [electric dipole with an incident source](../../operational_coarea/star_transport/README.md).

Call the central arrangement $S$. The electric field of smallest squared norm sends $-1$ outward from the centre on its three bonds. It is a gradient of a point function and satisfies all divergences. Write $S_e$ for moving one colour into either neighbouring vacancy by the directed edge $e$. Use the two real launches
$$
 \psi_s=Z^{-1/2}(S+s\eta\sum_{e=1}^6 S_e),
 \qquad s=\pm1,\quad g=33/2,\quad \eta=1/(2g),\quad Z=1+6\eta^2 .
$$
This coefficient is the first energy-lowering correction to $S$ along the six exits. The cost difference $g$ is computed below. Coherence and the relative signs are supplied. The stocks never include a double.

* **Swaps.** Keep the native signed electric write of every exit. The field change is −1 along that edge. The radiative displacement travels with the stock.
* **Minimum.** In each of the seven words independently set the mean to the minimum Gauss solution, with the c5 vacuum about it. This additional preparation removes the transverse part of the exit write. It extends outside the local star.

The first mean has squared norm 3. After each exit the squared norm is 4 for swaps and $3+\mathcal R_e$ for minimum, where $\mathcal R_e$ is unit-contact resistance. Indeed the longitudinal projection of the exit edge has squared norm $\mathcal R_e$ and is orthogonal to the initial field, whose value on that edge is zero. The replay obtains this by subtracting the cycle projection from identity. The receipt lists squared means averaged over the preparation. Vacuum fluctuations are common. For either prescription all field-only and material load readings agree between signs.

### The common energy measurement

On separate copies sum the odd dressed exchange probabilities and eight times the squared load differences over contacts. This is the mean of
$$
 H=\sum_{ij}\left[(1-S_{ij})/2+8(L_i-L_j)^2\right].
$$
Use all contacts after release and park c2 during this exposure. There is no independent electric potential term in this generator. A separate field energy comparison between signs also vanishes, since words are orthogonal and their populations agree.

The diagonal on $S$ is $6(8+1/2)+3/2=52.5$. On an exit it is $8(8+1/2)+2/2=69$, hence $g=16.5$. Each exit couples only to $S$ among the seven alternatives. Let $F_e$ be the overlap on that exchange. Then
$$
 E_s=52.5+\frac{6g\eta^2-s\eta\sum_e F_e}{Z}.
$$
For swaps $F_e=1$ so $E_- - E_+=12\eta/Z=132/365$. A diagonal rephasing on the six exit words thus changes a measurable work at fixed field and load statistics. An arbitrary rest offset per stock drops out. This is a difference of mean energies, with no sharp frequency claim.

**Binding check.** On these trivalent charts any four occupied owners have at most three internal edges. Disconnected supports have at most two. Thus the positive exchange term and the load term give $H\ge48+16Q$, with $Q$ projecting onto disconnected final occupancy. Conservation of the measured mean implies a connected probability of at least $1-(E_s-48)/16>0.70$ for the isolated body at every exposure for both signs. Initially it is $1/Z>0.994$. The bound does not identify a stable particle or guarantee rigid motion.

**Active source check.** Put a second swaps star at 0 and switch its phase, leaving the probe sign fixed. For faces 43 and 21 the closest centres are respectively 9 and 13 hops away. Use the probe's local occupancy centroid in its radius-three neighbourhood, with zero contribution outside. Every launch word is within radius two. Its first two derivatives are those of the isolated probe. In fact the support of the double commutator extends at most two more bonds. It misses the radius-two diagonal source switch. Equivalently, through one hop on either side of the centroid all common terminal histories near the probe have the same source spectator. Its common displacement cancels from their overlaps. The source energy comparison on matched copies uses the source contacts alone, where the probe displacement likewise cancels. Use face 9 only for an isolated probe. This inference allows the c5 correlations on the whole mesh. It concerns the initial acceleration with unchanged enrollment and no intervening field propagation. It cannot exclude a retarded response.

## Deriving the signed acceleration

Let $d_e$ be the exit displacement projected **away** from the pole. The receiver averages the four occupied positions to obtain $X$. Write $J_{ef}$ for the overlap between two exits of the same tip after returning to $S$. For swaps all $F,J$ equal one. For minimum they are $\exp(-K/72)$ with $K$ the [c5 cost](../cone/README.md#first-response-from-the-shared-electric-records) of the edge, or the difference of the two outward edges respectively. The measurement keeps all terminal words and all photon outcomes.

For an impulse multiplying each word by $\exp(ikX)$ and for a zero-impulse release the results are
$$
 B_s=\partial_k^2 E_s(0)=\frac{s\eta}{16Z}\sum_e d_e^2 F_e,\qquad
 -\ddot X_s=\frac{s g\eta}{4Z}\sum_e d_e F_e+
 \frac{\eta^2}{8Z}\sum_{\text{same tip }e<f}(d_e+d_f)J_{ef}.
$$
The work curvature follows from $X_e-X_S=d_e/4$. In the double commutator each intermediate word contributes its two exchange amplitudes times the sum of launch coordinates minus twice the intermediate coordinate, for the inward sign. At equal endpoints the outward vacancy displacements sum to zero by harmonicity and cancellation of internal bonds. A central word and an exit give the two diagonal insertions with difference $g$. For different tips the path through $S$ and the path through the two moved colours cancel, with equal electric sums. For the same tip only $S$ remains. The [test](test_composite.py) enumerates all one-exchange images of all seven words and checks the complete signed coefficients.

For swaps $\sum d_e=0$, $\sum d_e^2=1$. At $s=+$ this gives $B=0.00188356$. With the minimum preparation the corresponding values are close to 0.001879. **This is also a polarization response.** The lower never moves between the initially occupied words. The charge dipole there equals $4(X-X_{\rm centre})$, so the two impulse calibrations are linearly dependent. These experiments alone cannot infer a rigid body's translational inertia.

| Probe face | Range in pitches | Swaps, either sign | Minimum, lower $E_+$ | Minimum, higher $E_-$ |
|---|---:|---:|---:|---:|
| 9 | $2\sqrt3$ | 0 | −5.7933 × 10⁻⁷ | +5.7574 × 10⁻⁷ |
| 43 | $3\sqrt3$ | 0 | −2.1406 × 10⁻⁷ | +2.1273 × 10⁻⁷ |
| 21 | $4\sqrt3$ | 0 | −7.6558 × 10⁻⁸ | +7.6075 × 10⁻⁸ |

All entries are inward acceleration in pitch per squared exchange exposure. The higher preparation has negative work curvature.

## Why compact swaps remove the leading term

Use the [closed mesh limit](../mesh_limit/LIMIT.md) with $R\to\infty$, $R/K\to0$ and $K$ subdivisions per original edge. The following comparison covers any fixed number of stocks in vacancies prepared from a common c5 blank by a fixed finite coherent sum of local dressed swap histories, with coefficients fixed on both charts. Assume norm bounded below before normalization. Measure a diagonal terminal relative position bounded polynomially in $R+m$ after $m$ hops, agreeing with its planar reading on the developed patch and growing there at most polynomially in $m$. During a fixed exchange exposure keep c2 parked.

Two histories giving the same terminal word have electric difference $J$ of zero divergence by Gauss. If the total number $m$ of exchanges is less than a sufficiently small multiple of $R$, the histories lie in a common regular disc. Their difference is a sum of face boundaries $J=Cz$, where $C$ maps faces to oriented seams. The integer weights can be obtained by counting crossings from outside. They have magnitude $O(1+m)$ on $O((1+m)^2)$ faces. The c5 cost now contracts the covariance with $C^\top J=C^\top C z$ on **each** side. On the regular patch these Laplacians are sums of centred second differences.

By the [mixed difference estimates](../band_drift/LIMIT.md#from-heat-bounds-to-individual-bond-slopes) at order four, each pair of such second differences of the cone-minus-plane kernel is $O(R^{-3})$ uniformly on a smaller disc. The analytic filter remainder has the same bound by writing each Laplacian as finite differences of first differences. Consequently the overlap difference is $O((1+m)^6 R^{-3})$ by the exponential's Lipschitz bound on nonnegative costs. The exchange and diagonal coefficients agree locally. For fixed stock number their absolute row sums are bounded by a constant $M$ independent of mesh size. Summing pairs of paths of total order $m$ multiplies this bound by at most a constant times $(2M|\tau|)^m/m!$. This sums even with the pointer polynomial. Beyond the local disc the factorial tail times the polynomial in $R+m$ is smaller than any inverse power. The same proof for the identity controls normalization.

Thus **at each fixed exposure the cone-minus-plane reading is $O(R^{-3})$**. The compact star's planar mean shift vanishes by threefold symmetry, including relabeling the three equal-charge colours. There is no inverse-square term for this protocol. Longer observation times scaling with range, a moving c2 field and nonlocal initial dressings fall outside the proof.

## Independent minimum dressings retain an inverse square

Take the notation $t,h,A,D$ for a unit colour from the [one-edge slope proof](../band_drift/LIMIT.md#an-affine-approximation-with-measured-slopes). Let $u_a$ be the three centre-to-tip vectors of length $1/\sqrt3$. Each exit has vector $-u_b$ for $b\ne a$ and midpoint displaced from the centre by $u_a-u_b/2$. Average over the six vertices of a regular hexagon. The three occurrences of either sublattice have zero mean centre offset. The two opposite sublattices cancel orientation-dependent constants. For each $b$ the sum over $a\ne b$ of exit vector times midpoint offset is $2u_b u_b^\top$. Contracting with the one-edge gradient of $th[D-A+2A(\hat u_b\cdot\hat x)^2]/|x|$ gives
$$
 R^2\,\mathrm{mean}\sum d_e F_e\longrightarrow th(-D+A/2).
$$

For the sibling exits the common dual face is at centre plus $2u_a$. Its corner is $v=-u_a$. The two-hop cost is the cone corner stencil $P_v$ with flat factor $t^3$. Its first moment is along $v$ with length $\sqrt3$, so its overlap slope uses $3t^3 h[D+A-2A(\hat v\cdot\hat x)^2]/|x|$. The same finite-translation proof applies to this linear combination of adjacent differences. In the six-centre average the unshifted sum is $-1/2$ times the radial corner sum of the [six-owner proof](../mesh_limit/LIMIT.md), hence gives $t^3 h(9A+6D)/8$ after multiplying by $R^2$. Shifting the six terms by $-2v$ adds $-3t^3 h(D+A/2)$. Both contractions use the directional means $1/2$ and $3/8$ for squared and fourth powers of the radial cosine. Therefore
$$
 R^2\,\mathrm{mean}\sum_{\text{same tip }e<f}(d_e+d_f)J_{ef}
 \longrightarrow -3t^3 h(A+6D)/8.
$$
Together the two terms give $R^2(-\ddot X_+)\to-9.24141\,10^{-6}$. The independent smooth angular integral checks both contributions before expansion at $R=120$ to relative error below 0.001. This gives no finite-mesh rate.

## Replay from RER

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/composite
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.composite.measure --verify
python -B -m pytest -q "$D"
~~~

The replay regenerates the calibration on the full mesh, checks it at ten significant digits and uses that rounded bank for the predictions. The signed zeroes and locality statements follow analytically. The remaining numbers are double precision with no sampling claim. OW-26 remains open on ordinary active mass, passive universality, physical units and strength.
