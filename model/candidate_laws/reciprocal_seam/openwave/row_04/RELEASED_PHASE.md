# Where can observers recover the phase of a released pair?

On the Level 202 camera centered at station 1557806886, 37 sharp primary contacts register a weak-pair birth. On fresh coherent copies of each preparation, open every enrolled six-seam circuit inside the radius-24 camera. At **eight births** the two endpoints and the forming link retain the entire phase contrast through arbitrarily many free field updates. At **29 births** a magnetic register outside that instrument distinguishes the two alternatives at every positive tick. All 37 sources enter the comparison. The field step is the specified one third. The camera boundary and open faces are part of the apparatus. [Camera and signed contact words](phase-aperture.json) · [Classification by source and receiver](phase-domain.json) · [Electric law](../../SPEC.md#electric-seams)

The prepared excitation consists of two weak stocks and their electric record. The two native alternatives exchange which endpoint reads upper or lower. Their fluxes differ by one unit of charge. Each native collar outcome retains the relative phase between the two alternatives. Measuring which endpoint carries the charge on the coherence copy would erase that phase. The archive's sharp charge reading selects the contact on a separate preparation. A quiet ordinary service returns the material words with amplitude one. A booked transfer to a neighbor carries one of those stocks to the receiver and adds its signed current along the booking. [Birth operator and joint sign effects](flux_phase.py) · [Source and transfer replay](released_phase.py)

The local detector compares the endpoints and the electric readings on the one- or two-link path connecting them. Its two phase settings measure the real and imaginary parts of the off-diagonal density matrix element. The interference visibility is twice its magnitude. If the two alternatives leave identical words on all unread registers, the local contrast has magnitude one. If even one unread sharp register contains different values, the partial trace removes the cross term and the visibility is zero. This statement takes sharp initial field words and a reversible coherent extension of the specified field update, with a possible phase on each word. Unknown field phases can rotate the two quadratures. An unread copy of the branch label also removes the cross term. These are ideal register comparisons; finite-resolution instruments have their own sensitivity. [Two-quadrature calibration and phase controls](released-phase.json)

| Open camera | Owners | Paired / enrolled gateways | Enrolled hexagons | Ordinary births, unit / zero local visibility at every positive tick | Booked deliveries on prepared copies, unit / zero |
|---|---:|---:|---:|---:|---:|
| Radius 8 | 109 | 144 / 131 | 20 | 1 / 1 | 0 / 5 |
| Radius 24 | 901 | 1,296 / 1,148 | 188 | 8 / 29 | 17 / 109 |

Both cameras share a center. The smaller panel is nested inside the larger one. Every simple cycle of six enrolled seams supplies one oriented face. The booked panel tries both endpoints and every enrolled neighbor other than the partner, with the receiving stock prepared vacant. The aggregate counts refer to these possible bookings. The named catalogue comparison uses separately recorded terminal appointments. The release calculations give differences between the two field words and are independent of any common initial electric reference. The material outside the release stays quiet. [Complete chart classifier](phase_domain.py) · [Independent cycle enumeration and native step tests](test_phase_domain.py)

## Counts on a positive specimen and a distinguishing control

The rank-16 contact between 1557806313 and 1557806318 has zero differential curl. Its rank-25 neighbor 1557806315 has a recorded vacancy opposite a single. On matched copies the two original stations measure the ordinary release, or the second station and the receiving neighbor compare the delivered pair after a booked swap. Each setting uses 8,192 simulated repetitions. At zero, one, three and seven free field updates, the simultaneous 99% lower visibility bound is at least **0.930** for both instruments and both coherent field evolutions. The copied-sign controls have upper bounds at most **0.093**. The second evolution rotates the relative phase each tick by a factor of $(3+4i)/5$. At the first delayed read of the original pair the two opposite-sign counts are 6,575 and 832 with that rotation. Omitting either path link after the booked transfer removes the phase contrast. At the rank-49 comparison, both coherent field evolutions give upper bounds at most **0.097** for the three positive sampled waits. Confidence applies simultaneously to 72 binary proportions under the independent simulated-copy model. [Count banks and intervals](local_visibility.json) · [Local calibrated detector](local_visibility.py)

Bernhard's catalogue supplies a separate source selection. Take its lower-Z and upper-Z representatives at each of the three Level 202 settlements, radii 2,582, 3,000 and 7,904. The source, forming partner and third receiver have matching copies of the terminal result at all six specimens. Five receivers started with a prepared single and one with a vacancy. On matched coherent copies all six ordinary births and all six named transfers retain distinguishing magnetic information at every positive tick on both radius-8 and radius-12 charts. A receiver can therefore record the delivered sign while its local instrument lacks the relative phase. These six cases test the catalogue's declared representatives. Their count gives no population fraction for the catalogue. [Matched catalogue and receiver records](catalogue-phase.json) · [Native excitation index](../flux_settling_20261203/excitation_catalogue/README.md)

The source IDs below are native address offsets. The paired storage rows, forming partner, receiving station and terminal bit copies are recorded for each lead. All three native manifests belong to release `20261203-electric-seams-v1`. [Public observations and manifest verification](../../RUNS.md#local-data-and-collider) · [Catalogue acquisition](catalogue_phase.mjs)

| Settlement | Lower-Z source → receiver | Upper-Z source → receiver | Native manifest SHA-256 |
|---|---|---|---|
| 2,582 | 1547753834 → 1547753835 | 1570993112 → 1570993115 | `51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1` |
| 3,000 | 1431127786 → 1431127787 | 1549558290 → 1549558291 | `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` |
| 7,904 | 1365534112 → 1365534115 | 1363182420 → 1363182423 | `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` |

## Why the classification holds at every tick

Let $C$ be the signed edge-by-face incidence matrix and $K=C^TC$. Write $j$ for the initial electric difference, supported on the forming seam or the delivery path, and $w=C^Tj$. Both alternatives start with the same magnetic readings. Their magnetic difference after one tick is $b_1=-w/3$, and subsequent free updates give

$$
b_0=0,\qquad b_{n+1}=(2I-K/9)b_n-b_{n-1}.
$$

If $w=0$, the entire field difference stays at $(j,0)$, so the endpoints and their path include every differing register. Otherwise $w$ belongs to the range of $C^T$. The restriction of $K$ there is positive definite. The maximum absolute row sum of $K$ is at most 12 on both cameras. Each hexagon has six edges, with at most one neighboring face across each edge. The classifier checks the bound on the actual matrix.

Suppose all magnetic readings agree again at some positive tick $n$. On the rational space spanned by $w,Kw,K^2w,\ldots$, the matrix $2I-K/9$ then satisfies a monic integer polynomial. Indeed $b_n=P_{n-1}(2I-K/9)b_1$ with $P_0=1, P_1=X, P_{k+1}=XP_k-P_{k-1}$, and vanishing on the generator implies vanishing on its whole span. The eigenvalues $x=1-\lambda/9$ on this space are algebraic integers. Every conjugate also occurs on the rational span and has absolute value less than one because $0<\lambda\le12$. A nonzero algebraic integer has nonzero integer norm, the product of those conjugates. Hence every $x$ is zero. Symmetry of $K$ then gives $Kw=9w$. Conversely, on that eigenspace the magnetic difference returns to zero precisely at multiples of three ticks. A native nine-edge control realizes that case, with the complete field word first restored after six ticks. Neither camera has a birth or delivery in this exceptional class. Thus the other nonstatic sources leave at least one distinguishing magnetic word at **every** positive tick. The proof gives no uniform lower bound on its measured magnitude. [Classification and resonant control](test_phase_domain.py)

## A receiver and a reversible test of the phase

At the rank-49 birth on 1557806150–1557806151, open the three joined faces surveyed by Bernhard. In the delivery experiment a booked exchange with a prepared vacancy moves the second endpoint to 1557806148. The archived rank-50 service on that connection read two unit loads. Preparing a vacancy distinguishes this controlled exchange from that service. Three held colour references balance the initial charge. Both native collar alternatives enter the detector. After one free update the endpoint-and-path detector reads opposite X signs with probability $1/2$. Including the whole first face recovers probability one on the declared phase-free coherent update. At two ticks the comparison needs the second face, and at three it needs the third. Reading every electric seam while leaving the magnetic faces unread also gives $1/2$. [Signed differences and aperture measurements](released-phase.json) · [Three-face wiring](../row_30/collective-wiring.json)

A second instrument reverses selected face updates, undoes the booking on the delivered copy, and applies the joint detector at birth. For one through six forward ticks, an exhaustive search over all eight face subsets at each return tick gives minimum costs of **1, 3, 6, 9, 12 and 15** open-face updates to restore the branch difference. The full matched adjoint gives opposite-X probabilities one for the intact birth, zero for the sign-reversed birth and one half with a copied branch bit. Changing the coherent lift while keeping every sharp reading fixed can change the one-tick return probability from one to zero under the same sharp inverse. Its matched adjoint restores one. A passive wait, a controlled return and the choice of coherent apparatus therefore have distinct experimental meanings. [Return experiment](phase_echo.py) · [Mask and phase checks](test_phase_echo.py)

OpenWave asks whether the particle state persists in free evolution. Reciprocal Seam supplies a positive finite-domain stability result for a measured pair correlation and an exact limit on where it can be read. Identifying that preparation with a physical particle requires an independent particle observable on the same release. A freely waiting material service and a deliberately booked displacement also have distinct source histories. The public M10 score has its own pinned construction. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

From the OPH root, run

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_04
for experiment in released_phase phase_domain local_visibility catalogue_phase phase_echo; do
  python -B -O -W error -m "$row.$experiment" --verify
done
node model/candidate_laws/reciprocal_seam/openwave/row_04/phase_aperture.mjs ../large-defect-collider --verify
node model/candidate_laws/reciprocal_seam/openwave/row_04/catalogue_phase.mjs ../large-defect-collider --verify
~~~
