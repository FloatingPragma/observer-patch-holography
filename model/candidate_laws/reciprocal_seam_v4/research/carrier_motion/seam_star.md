# Four positions from five electric comparisons

**2a · Observer measurements and effective fields.** P and K can follow a released positive on the same four sites by measuring the local electric field. They recover each signed transfer, including a reversal whose magnitude changes if the position is recorded before the return. Separated, each observer can do this in two stops. Together they need just one. The single-stop comparison works even when different copies enable different arms.

**2b · Consensus space.** The first four centres of the charge distribution cannot lie in a plane in any of the admitted material calibrations. Both local frames assign the same distances, positions and interval velocities up to their measured change of frame and error bounds. This is a local lower bound on spatial dimension. Four sites have affine dimension at most three in any embedding. They do not by themselves exclude further dimensions elsewhere.

[Proposition N.152](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=359) · [Proposition N.153](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=360) · [Single stop](seam_star_one.json) · [Reader](seam_star_one.py) · [Independent records at each home](seam_star.json) · [Two-stop reader](seam_star.py) · [Electric and location counts](seam_star_signs.json) · [Forward check](seam_star_check.json) · [Tests](test_seam_star.py) · [Finite identities](SeamStar.lean)

## Where the OPH results enter

- The [two-setting comparison and determinant](LocalAxes.lean) identify the axes from the material survey. [The arm-length argument](ArmLengths.lean) uses the bearing of the signed current. Its finite displacement identity applies component by component to this star.
- [The position comparison](LightMotion.lean) gives the change of a centre under a transfer. The same signed permutation argument applies here after interchanging the local names of two axes. [The new identities](SeamStar.lean) eliminate the two unmeasured residence differences and factor the Gram determinant. The [measured clock comparison](SeamClock.lean) supplies an interval check. Numerical registrations, count intervals and matrix tests are in the accompanying programs.
- [Proposition N.143](seam_dimension.md) supplies a dimension **upper** bound on a different, homogeneous scalar calibration. One cannot transfer that bound to these sites by matching the number three. The necessary test is a common range for the same prepared events.

## The short proof

In order, the neighbours of P (1549354128) are 1549354131, 1549354208 and K (1549486176). On copies of one preparation, allow a visit on an incident arm or hold for the same advance. Count positive electric signs in both cases. Write the differences in outward electric means as \(y_P\) on P's three arms and \(y_K\) at K towards 1549486179 and 1549486272. Only the first stop enters. Each contact uses its own difference of two ensembles.

1. **Read motion.** For the registered contact coefficients of the [joint split](../../openwave/joint_field/ACTION.md), the net changes of the three outer occupation probabilities are
   \[
             q=\begin{pmatrix}-2&1\\1&-2\\1&1\end{pmatrix}y_K-y_P .
   \]
   The two readings at K account for circulation in the readings at P. A full-transfer calibration tests this cancellation. The observers need neither the opening order nor an estimate of the time spent on an arm during the exchange.
2. **Test the dimension before choosing lengths.** Stack the three successive transfer rows into \(Q\). The determinant interval is \([-.01562758,-.01562665]\). For independent surveyed arms with positive lengths, successive centre displacements have Gram \(Q M Q^\top\), where \(M\) is the arm Gram. Its determinant is \(\det(Q)^2\det(M)>0\). This excludes a plane for these positions. No velocity law or homogeneous continuum enters.
3. **Compare descriptions.** Put each home at its own origin. Use the [independent stock and colour surveys](seam_ruler.md) to locate the same hub and endpoints. At each home accumulate the observed transfers, then compare the positions and velocities using the transformation fixed by these four shared sites. Open the separate location counts last.

The five comparisons are minimal **among subsets of these linear means with unrestricted residence differences**. If one P component is missing its corresponding transfer can change. If one K component is missing, a multiple of the corresponding column can be added to the transfer. This statement does not preclude a smaller instrument with a known schedule, other controls or different observables.

## Which data enter?

**1 · Registration.** Release **20261203-electric-seams-v1**, run **level202-r3000**, seed 2026120202. The manifest has SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The [registration](seam_star_source.py) checks both ends of the contacts, the seven rings needed for the field support and their common entries with the [longer survey](outer_chart.json). Its [receipt](seam_star_source.json) has SHA-256 **2017067c4bf8641d134a60493caf1e26adc68b0c3f2cb41b24537312db81296e**. The priorities 24, 38 and 39 match in both directions. This is the archived evidence.

**2a · Simulated follow-up.** Use the same guards as in the earlier ruler. Deliver a positive single by booking through 1549354209, 1549354211 and 1549354208 to P. Leave all three neighbours vacant. Enrol the incident matchings in priority order and revisit the first. The proposed split uses \(h=1/3,\ \kappa=18,\ \chi=1/108\) and exchange angle \(\pi/4\). The initial quadratures, preparation, choice to cycle these matchings, repeated copies and controls are supplied. The matching list is concealed from the readers. This does not establish that a single is released by the archived repairs alone.

At each visit use copies with the same preceding history. The held control suppresses just this exchange. For the second reading let the field advance once more on both arms of the comparison, holding matter. No intermediate measurement is made on copies that continue the release. On separate controls record the location after the third visit without selecting any outcome. A further preparation chooses an arm privately for each launch. The readers receive no choice frequencies.

**2b · Clocks.** Use local passive records on the bridges 1549354134–1549354217 and 1549486109–1549486106. Identify the common preparation. Compare the change of the local phase with the measured change of one passive advance on its unwrapped branch. Each shuffled mark admits just one integer. Each clock interval lies in [.00842676,.00842942] local modular units. The [reciprocal phase experiment](seam_clock.md) checks field pairing through the third stop. The continuation and the ability to compare at matched stops are supplied. No scheduler time enters the velocity.

## Why the field gives the motion

Write \(U\) for the three outward unit columns at P, \(R\) for a local selection of outward readings, \(C\) for the contact by face incidence and \(A\) for the diagonal of face counts. Set
\[
 S=h^2 CA^{-1}C^\top,\quad J=RU,\quad H=RSU,\quad G=R(2S-S^2)U .
\]
During the electric factor each gain at a neighbour decreases its arm's electric value by one. Let \(t\) be the integral of the three occupation changes over the unit factor parameter. This internal integral is eliminated before reading the clock. The electric factor changes the flux by \(h C^\top U t\) relative to holding. The subsequent magnetic shear leaves electric difference \(-Uq+SUt\). Holding both for a further field advance gives
\[
 y=-Jq+Ht,\qquad z=(H-J)q+Gt .
\]
This calculation permits correlated incoming charge and field, including a return that combines amplitudes. Within the enrolled choices \(\|q\|_1,\|t\|_1\le1\) since each copy enables at most one arm.

A booked unit move followed by one and two free advances reads the columns of \(H-J\) and \(H-J+G\). The first pilot alone measures the columns needed for the short proof. The registered columns give
\[
 9H_P=3I-\mathbf{1}\mathbf{1}^\top,\quad
 9H_K=\begin{pmatrix}-1&0&1\\0&-1&1\end{pmatrix}.
\]
Thus \(H_P=B H_K\) for the matrix in step 1. The reader estimates B from the pilot responses, rounds to small integers and retains all residuals. With error \(\epsilon\) per mean the transfer error for component i is at most
\[
  \max_j |(\widehat H_P-B\widehat H_K)_{ij}|+
           4\epsilon(1+\sum_k |B_{ik}|).
\]
The first two factors of \(\epsilon\) cover the estimated pilot differences, the other two the live differences. The three bounds are below \(2.46,2.45,1.83\) times \(10^{-6}\). The determinant is affine in any one entry with all others fixed. The reader evaluates all 512 corners in rational arithmetic, allowing every combination of those errors.

### What can the homes do independently?

Let \(F_P=11I,\ F_K=\left(\begin{smallmatrix}10&1\\1&10\end{smallmatrix}\right)\). The second pilot checks \(9G=FH\). Then \(d=9z-Fy\) satisfies
\[
 d_i(P)=5q_i-\sum q_j,\qquad d(K)=(q_3-q_1,q_3-q_2).
\]
P inverts by \(q_i=(d_i+\sum d_j/2)/5\). At K an arm common to all copies puts d on one of three different lines. Each resolved visit selects one line and a signed amount. With \(L=(F-9I)J+9H\) and its inferred integer approximation \(L_0\), the allowed component residual in \(d-L_0 q\) is
\[
 \max|9\widehat G-F\widehat H|+\max|\widehat L-L_0|
      +2\epsilon(36+2\|F\|_\infty)+10^{-12}.
\]
Here both maxima are over entries. The allowance is below \(1.81\,10^{-5}\).

If the arm varies privately at a visit, K can also read its end of KP at the first stop. The three outward changes at K sum to \(q_3\) since the circulation has zero divergence. This costs another \(6\epsilon\) in the bound on the first two transfers. The additional reading lets both homes recover the distribution independently for any mixture. Repeating the identity works for every finite sequence with the same preparations, support, timing and field calibration. The uncertainties add with each visit.

**A missed displacement.** In the uniformly mixed launch the incoming electric marginals have means \((0,1,0)\) and variance 18. At every factor parameter the probability of crossing is even in \(E-1/2\) by the detuning \((1-2E)/216\). Hence q and t are each constant across arms. The sum of the three outward columns is a gradient. Since \(SU\mathbf1=0\), the mean shift stays on the star through every further free shear. Both exterior linear means at K therefore agree with holding. With KP included, the observers recover about .166576 at each outer site and .500272 at P. The control which removes the KP change fails the location test. The obstruction is specific to the exterior linear means.

## Distance, direction, position and velocity

In each material frame the three outward bearings \(u_i\) are independent. The surveyed Gram has least eigenvalue above .10521 even after subtracting .00036 times the identity for .00012 entrywise error. The length convention admits an independent test here. As in the [earlier comparison](arm_lengths.md), require that the direction of the mean displacement agree with the signed current bearing with one positive gain. With the mixed launch, endpoint probabilities \(p_i\) and lengths \(\ell_i\), this requires
\[
 \sum_i p_i\ell_i u_i=\lambda\sum_i q_i u_i,\qquad
 \frac{\ell_i}{\ell_j}=\frac{q_i p_j}{q_j p_i}.
\]
Comparing the single-stop estimates with the separate mixed endpoint counts places both ratios to the first arm in [.999967,1.000033]. At exact readings the single starts at P and all \(p_i=q_i>0\), so lengths agree under this condition. Without the common bearing calibration the ratios are free. The absolute unit is a convention.

Take one equal arm as unit. The six distances are approximately 1 on the three contacts and 1.70130 between neighbours. The largest nominal distance mismatch is below \(4.58\,10^{-7}\). The height of P above their plane is \((\mathbf1^\top M^{-1}\mathbf1)^{-1/2}\) by imposing unit projection of each arm on the same covector and normalizing it. The mixed launch moves the centre by [.09357,.09392] along the normal toward that plane. Both homes have a lower bound .00733 on six times the volume of the tetrahedron of the first four centres in cubed material units.

For \(a_i=\ell_i u_i\) and cumulative outer occupations \(p_i\), the centre is \(x_P+\sum p_i a_i\). The interval velocity is \(\sum q_i a_i/\Delta\tau\). The signed axes fixed by the four matched sites give the unique affine transformation
\[
 x_P^{\rm frame}=(0,1,0)+(-x_{K2},-x_{K1},-x_{K3}).
\]
Apply its linear part to velocity and multiply by \(\Delta\tau_K/\Delta\tau_P\), nominally 1.00000638. The independent two-stop estimates differ after transformation by at most \(2.74\,10^{-7}\) steps in centre and \(2.43\,10^{-5}\) steps per modular unit in velocity. These are differences of nominal estimates. The stored intervals carry the larger clock, count and survey errors.

| Visit | Neighbour | Signed transfer near | Signed rate interval along the arm |
|---|---|---:|---:|
| 1 | 1549354208 | .499728 | [59.28,59.31] |
| 2 | 1549354131 | .250109 | [29.66,29.69] |
| 3 | 1549486176 | .125031 | [14.83,14.85] |
| 4 | 1549354208 | −.188321 | [−22.36,−22.33] |

The independent readings predict 32 reserved site frequencies, 16 per home, within \(2.60\,10^{-7}\). Using the extra contact without assuming any common arm and adding the mixed control gives 40 comparisons within \(7.72\,10^{-7}\). The 24 single-stop forecasts, including mixed and marked controls, pass within \(1.63\,10^{-7}\). These tests reuse the same location counts. Recording the position before the return reduces its magnitude by [.00110,.00118]. Swapping the marked and unmarked records fails. A reversed pilot and inconsistent clock pairing also fail.

## Instrument and independent calculation

The simulated signs use seed 20261216772 and \(2^{65}\) trials per electric mean. The detector sign has mean given by the electric value divided by 80 and clipped to the unit interval about zero. The generator uses the linear expectation. The widest Gaussian has standard deviation below 4.57. The common bias is at most 1, the occupation shift at most 1 and the added coherent displacement in the measured quadrature at most \(2(4.57)(.267)\). Even allowing the absolute exchange series mass \(e^{4\pi/4}\) on each side, the Gaussian tail beyond 80 is negligible at the rounding allowance. Cauchy–Schwarz bounds the off-diagonal tails by the corresponding diagonal ones. The count error used here is \(\epsilon=1.5\,10^{-7}\). Conditional on independent sign sampling at the computed probabilities, allowing \(10^{-9}\) for rounding, the Hoeffding union bound for up to 200 means is \(400\exp[-2\cdot2^{65}((\epsilon-10^{-9})/160)^2]<6.49\,10^{-26}\). The location and bridge counts use \(2^{48}\) trials and an allowance \(2.5\,10^{-7}\) per bin.

The generator sums exchange histories by quadrature over residence fractions. The [separate calculation](seam_star_check.py) instead evolves the eight relevant oscillator directions through degree 9. It checks 100 individual field means including both sides of the marked return against the simulated data within \(3.37\,10^{-8}\) and endpoint frequencies within \(4.91\,10^{-8}\). In the stopped copies the final material shift must propagate through every subsequent free field shear. Holding the material leaves the field free. The generator and the independent check both implement this continuation.

For the oscillator bound let \(b(s)\) be the maximum creation coefficient over the occupied alternatives at internal parameter s. The integrated coefficient is \(\lambda=\int b<.267\). The norm at degree at least n can grow only through the boundary from degree \(n-1\), at rate at most \(\sqrt n\,b(s)\) times the preceding tail norm. Induction bounds it by \(\lambda^n/\sqrt{n!}\). Integrating the return across degree \(N=9\) gives a projected vector error \(\delta\le\lambda^{N+2}/((N+2)\sqrt{N!})\). For the measured mean the bound is
\[
 (2+4\cdot4.57\sqrt N)\delta+
 (1+2\cdot4.57\lambda)\frac{\lambda^{2N}}{N!(1-\lambda^2/(N+1))}
 <4.2\,10^{-9}
\]
using the recorded integrated coefficient. The compressed generator has norm below 2.12 and the order 24 exponential remainder is below \(10^{-17}\) per factor. These are truncation bounds. Floating arithmetic and the generator's quadrature are checked by agreement of the two methods.

**One comparison on the same moving release.** [Three pulses and a return](seam_cross.md) separate the field shift on the returning arm from the reading at the shared contact. Five first differences predict the sign of a change of about 6.7 parts per million in the fourth location probability.

**Domain.** The results concern distributions reconstructed from repeated measurements on a four-site preparation. They determine no trajectory between detections on an individual copy. The two material layers cannot by themselves supply a macroscopic range along the normal. The [regular scalar prediction](wick_track.md) uses its own continuation. A shared range calibration with those field measurements, and a source-induced change of that calibration, remain open. [Replay commands](RECONSTRUCTION.md)
