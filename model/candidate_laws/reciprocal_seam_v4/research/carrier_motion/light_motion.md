# Can two observers recover charge motion without observing the destination?

[Spacetime paper, Propositions N.107–109](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=300)

**Yes, in a prepared nine-site experiment.** P and W calibrate different directional comparisons. Each recovers three independent spatial directions, the nine positions and how the probability of finding the charge changes over five matched intervals. They can predict the result of asking at any site even though the reconstruction uses no such query during the release. An independent position detector then checks the predictions on fresh copies.

**2a · Field measurements.** A strict write leaves a signed electric signal at W and T. Active turns of the moving colour implement the spatial translation factor of a plane wave on this comparison. Reversing the source reverses both readings. An incoming field with an independently measured distribution of bearings remains to be identified.

**2b · Consensus.** Distances leave two possible matches of the anonymous sites. Time histories leave one. One orthogonal map relates the two fitted frames, and conversion of matched local clock intervals relates their velocities. Intermediate paths within an interval, any individual unobserved destination, light speed and curvature remain undetermined.

[Holographic target](RECONSTRUCTION.md#the-holographic-target) · [Finite identities](LightMotion.lean) · [Controls](test_light_motion.py) · [Replay](RECONSTRUCTION.md#provenance-and-replay)

## The measurements

Use release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202. Run manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The [six traced rings](phase_chart.json) have SHA-256 **1915765265cbfa72a7f72335c40ed8d6e82d2fa953276f256d2bf4e62d9a2310**. The enrolled contacts, faces and order come from this release. All new readings are simulated follow-ups. The source has the same strict comparison rule as a catalogue birth. This experiment does not track the earlier event at r13952.

The [split action](../../openwave/joint_field/ACTION.md), balanced preparation, unit material step, marked transfers, repeatable launch, coherent colour control and detector settings are supplied. Use the [five intervals of the joint passage](joint_passage.md) with exchange angle π/4, field step 1/3 and electric coefficient 1/108. The positive colour starts at P (1549354416). The first instrument uses marks at P, X, H, Y, Z. The other uses K, V, W, T. W (1549354392) reads WZ and T (1549365880) reads XT with the outgoing sign reversed. Each instrument compares the records of its selected electric receiver, the source and the final colour. The protocol supplies access to those comparisons across the patch. No claim is made that one untouched home journal already contains them.

After the second interval, compare a double and vacancy on 1549365844 and 1549365876. Balance the double with held positives at 1549365847, 1549365976 and 1549366000. The [strict terms](../../../reciprocal_seam/electric.py) give flux change 3 or 0 with probability one half each. The amplitude and change depend only on the labels. Thus the same alternatives act by electric translation on each incoming field component. Write \(s=1\) for a change and \(s=-1\) otherwise. Retain all trials. On fresh reversed copies exchange the initial stocks, add three to the balancing flux on the source and obtain changes −3 or 0.

The exact [forward check](light_check.py) starts from the changed minus unchanged flux. With magnetic difference zero, apply the magnetic and electric shears successively. On all eight tree edges the difference vanishes before each of the three remaining exchange intervals. A displacement commutes through the exchange drive on these edges at those times. The terminal probability therefore does not change with the source sign. After the final shear the electric differences are **1/729 at W and 7/2916 at T**. Inserting the same jump directly on PV would change a participating edge immediately. The isolation argument would fail.

## What an active angular measurement does

[Local signs](light_ports.json) · [Calibration](light_plan.py) · [Forecast](light_plan.json) · [Counts](light_capture.json) · [Reader](light_score.py) · [Comparison](light_score.json)

The paired conjugate pulses of the joint passage give three-colour rotations \(R_a\) about measured directed arms. Select a unit axis \(n\) by conjugation, a spatial frequency \(k\) and \(m=64\). With \(D=R_n(\pi)\) and \(h=k/(4m)\) apply
\[
 U_a=\left[R_a(h)D R_a(2h)D^{-1}R_a(h)\right]^m .
\]
Apply the turn on one end before its exchange interval and undo it there afterwards. For an arrival the effective mark is the inverse of that for a departure. A return cancels, even with arbitrarily many exchanges inside the interval. All amplitudes with the same endpoints in that interval carry the same mark. The electric field continues to evolve throughout. On a tree visited once per edge there is a unique sequence of endpoints for each terminal.

Conjugation replaces \(a\) with \(2(a\cdot n)n-a\). The symmetric product agrees through second order with \(R_n(k(a\cdot n)/m)\). Both tails are bounded by \(e^{k/m}(k/m)^3/6\) using the sum of the generator norms. Orthogonal factors preserve the norm. For \(L\) crossed edges of net displacement \(x\) the accumulated operator error relative to \(R_n(k n\cdot x)\) is at most
\[
                         L k^3 e^{k/m}/(3m^2).
\]
This proves uniform convergence on bounded paths and bounded frequency sets. For three crossings at \(k\le3.1\) the allowance is .0077.

Read the signed circular return \(F_j\) averaged over twelve inputs after the additional turn \(R_n(j\pi/2)\), \(j=0,+1,-1\). On the chosen route the mean is \(f_j=\operatorname{tr}(R_n(j\pi/2)U)/3\). A binary sign suffices to sample the signed projector difference, with an unbiased sign on its zero outcome. For terminal hit indicator \(I\) and electric angle \(\theta=1/8\), obtain real and imaginary parts on separate cohorts.
\[
 Z=\langle I e^{i\theta E}\rangle,\quad
 Y_j=\langle I s F_j e^{i\theta E}\rangle,\quad
 Y_j=i g f_j Z,\qquad g=\tan(\theta\Delta/2).
\]
Indeed the source difference and sum multiply the same route phasor by \(e^{i\theta\Delta}-1\) and \(e^{i\theta\Delta}+1\). A separate held run with \(I=F=1\) gives \(g\). The signs resolve \(g\) at W and T to \(0.000085736\pm0.000000026\) and \(0.000150037\pm0.000000028\) respectively. Use the same positive calibration on reversal. Erasing the source label removes the contrast. Misses enter with value zero.

The complex number \(B=\tfrac34(2f_0-f_+-f_-+i(f_--f_+))\) is a unit circular matrix element. It inherits the operator bound for the spatial character \(e^{ik n\cdot x}\). Calibrate the axes with pairs and triples of local turns. Calibrate \(k\) from the argument for one unopposed turn on the first positive branch. For the first experiment, the earlier [six-site survey](joint_frame.json) fixes the normal through PVX toward T. Use five settings with measured frequencies inside [2.9,3.1], axial cosine at least .995 and transverse magnitude at most .1. The generator checks the forecast digest before sampling. No angular distribution of the incident field was measured in this step.

* Both receivers give aligned sines above **.939** after the sampling allowance on the W and T routes. The largest complex discrepancy at the central estimates is below .000582. The central ray gives zero sine within error at X.
* Inverting the PW mark reverses only the W route among these three routes. Reversing the source reverses both W and T signals.
* The spatial factor is active. Independent experiments on the source and the mark could reproduce this factorized mean. A [passive aperture](sky_aperture.md) faces a separate constraint. This experiment alone cannot assign the chosen \(n,k\) to an incoming Maxwell mode.

## A second experiment with unknown sites

[Two anonymous surveys and separate checks](light_blind.json) · [Inversion](light_motion.py) · [Predictions](light_motion.json) · [Opening the codebooks](light_check.json)

Each home calibrates nine settings by booked full exchanges to anonymous endpoints, then returns the charge without marking the delivery. Calibration uses the same arms as the release and restores the transferred flux. The inversion takes the held reading and anonymous tables only. The two codebooks, direct queries, order of visits, earlier positions and field chart are withheld from the function that does the reconstruction.

**Coordinates.** P uses PV, PK, PW as local axes. W uses WZ, WP, WY. The names specify the apparatus. The reader gets pair signs. For each of three short scans use the electric contrast to measure \(B\) for every calibration endpoint. There are at most three transfers and \(3k<\pi\). The phase is unambiguous. Divide the phase by \(k\) to obtain the three projections \(y\). If \(G\) is the local Gram, the coefficients relative to the launch are \(G^{-1}y\). The least eigenvalue exceeds .105 after uncertainty. The coordinate radii are .02029 at P and .01281 at W. Three measured differences from the reference give a matrix within .123 in maximum row sum of a signed identity matrix. Every compatible such matrix is invertible. The three measured directions are required within this Euclidean measurement model. The experiment has no sensitivity to extra directions invisible to every selected arm.

**Motion.** Mark all contacts through a chosen cut. Always complete the entire release. Read only the source, the electric signs and the final occupied colour summed over destinations. There are six possible cuts including the launch. Separate repetitions use different marks. Write \(p_i\) for the total probability of final routes at site \(i\) at the cut and \(z_i\) for their contribution to the complex final electric mean. The latter can have either sign in each quadrature. No position measurement interrupts the motion.

For each site take one and the two real combinations defining \(B\) for five calibrated scans. This gives eleven rows of a matrix \(M\) with nine columns. Orthogonal terminal charges add incoherently and all routes passing a particular site at the cut have the same mark through that cut. Consequently the unconditioned colour signs give \(Mp\). The two linear combinations of the complex \(Y_j/(ig)\) give the corresponding rows of \(Mz\). Use the total electric mean for the first row. The spatial filter columns come from the booked colour measurements. They need no approximation by ideal plane waves. One scan is kept back at every cut.

| Comparison | P instrument | W instrument |
| --- | ---: | ---: |
| Probability radius per site | .000001077 | .000001118 |
| Complex electric radius per site | .01619 | .00983 |
| Largest probability discrepancy on unused scan | 8.62 × 10⁻⁹ | 1.06 × 10⁻⁸ |
| Largest electric discrepancy on unused scan | .000164 | .000123 |
| Largest discrepancy against direct site probabilities, including sums over prefixes | 1.29 × 10⁻⁸ | 1.51 × 10⁻⁸ |
| Largest discrepancy against direct electric readings, including sums over prefixes | .000231 | .000220 |

**Agreement.** Pairwise distance intervals admit two site permutations. The alternative disagrees on a probability by .25010. The unique match agrees to \(2.57\cdot10^{-8}\). Erasing the time histories restores the ambiguity. Repeating one axis makes the inversion fail. Within the class of disjoint unit transfers, each resolved increase needs an equal decrease at an adjacent site. Both instruments identify the following eight transfers, exhausting a single pass on a nine-site tree. The names were opened after the fit.

| Matched interval | Directed step | Transferred probability |
| --- | --- | --- |
| 1 | PK | .499728 |
| 2 | PV | .250104 |
| 3 | PW, VX | .125027, .125014 |
| 4 | WZ, XT, VH | .062474, .062466, .062508 |
| 5 | WY | .031267 |

Weight errors are below .00000224 before display rounding. W and T are both one step from Y. Only W lost the measured amount in the last interval. Separate terminal queries verify the result by summing over descendants of each inferred prefix. Summing includes the option of staying at that site.

One orthogonal transformation relates the fitted launch-relative positions to within .000126 step. Individual displacement vectors agree within .000179 and changes in mean position within .000044 step. These are residuals of the central estimates. The error bounds on the measurements are larger. The earlier [echo ranges](echo_path.json) with [their keys](echo_checks.json) and the [additional four pairs](joint_compare.json) give 80 comparisons. Every raw distance agrees within .000082 step. These checks reuse the earlier material apparatus and concern the same model.

**Optional sharper result.** Suppose every step uses one of the three calibrated arms with a sign. Each position interval contains a single integer triple. In this basis the match is
\[
 (x,y,z)_P\longmapsto(-x,-z,-y)_W .
\]
It preserves the Gram with unit diagonal and off-diagonal \(-1/\sqrt5\). The Gram agrees within \(4.1\cdot10^{-8}\) with the measured entries. This common realization reproduces the 80 squared ranges within .00000343 for a .000053 allowance. The continuous rank and site match were obtained before imposing this hypothesis.

**Velocities.** On each history divide the displacement by the observer's matched modular interval. For the mean velocity weight the displacements by the table. Each [local clock](joint_passage.md#how-are-five-intervals-identified) is disjoint from the source and moving contacts. The two darts on each link lie on one traced face, of length 96 at P and 24 at W. Hence its curl row vanishes and its evolution factors out of the marked action. Use one clock advance per pair of split factors with no additional advance during control pulses. Under this supplied matching, a crossing has speed [118.633,118.670] steps per P passive unit and [.0074780,.0075321] per W active unit. Transform the displacement and multiply the velocity by the ratio of P duration to W duration. The [triangle check](clock_triangle.md) tests time transfer at stopped events. None of these assumptions equates a scheduler step to universal elapsed time.

## A finite holographic inverse

[Four-scan reader](light_table.py) · [Two reconstructions](light_table.json) · [Proposition N.109](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=303)

**Which questions on the reconstructed space can the two instruments answer from surface comparisons?** Fix one cut and one cohort. Take any function of the position at that cut, the strict source answer and the two terminal electric signs. The two observers recover its mean. This includes joint events and products on that record. Joint conditioning gives information lost when charge and field are reported separately.

There are nine positions and eight combinations \(b\) of the three bits. Let \(X_{ib}\) be the corresponding joint probabilities. Keep the indicator of \(b\) when combining the signed returns into the two real rows per direction. Then \(D=MX\), with first row the eight unconditional frequencies. Every column uses the same spatial matrix because the colour mark depends only on the prefix. The argument neither divides by the small source contrast nor assumes that position and electric readings are independent. To obtain the mean of a function \(f\), weight \(D\) by \(L^\top f\), where \(L\) is the inverse of the selected square matrix.

Choose the four directions among the first five with the smallest inverse norm in maximum row sum, using booked measurements only. P takes settings 1, 2, 3, 5 and W takes 1, 2, 3, 4. Exact elimination on integer counts gives norms below 27.173 and 10.072. The reader evaluates the decoded tables in rational arithmetic before converting to decimals. The uncertainty bound for the probability column below applies to each column with this inverse. It is below .00000332 per entry, hence below .00024 for every mean with \(|f|\le1\). For arbitrary distributions read by a total and two linear comparisons per direction, four are necessary. Three directions leave a null vector of sum zero. Adding and subtracting a small multiple from a positive uniform column gives indistinguishable alternatives. This lower bound concerns the paired instrument and unrestricted distributions. It need not hold for a known family of preparations.

The two instruments agree to \(2.60\cdot10^{-8}\) on 864 entries, covering six cuts and two separate cohorts. The independent final site tests and their earlier prefix sums agree to \(2.88\cdot10^{-8}\). This is a comparison of the central estimates. The direct records are the same checks for the two reconstructions. For example keep both source outcomes, use the sine cohort and compare the conditional electric signs at the final cut.

| Electric comparison | P reconstruction | W reconstruction | Direct site queries |
| --- | ---: | ---: | ---: |
| WZ sign at W arrival minus Z arrival | .0874331 ± .001331 | .0874329 ± .000507 | .0874331 ± .000011 |
| XT sign at X arrival minus T arrival | .0691365 ± .000879 | .0691363 ± .000335 | .0691363 ± .000007 |

At W the two conditional means have opposite signs, about +.047045 and −.040388. A product with the same position frequencies and the same three-bit frequencies gives exactly zero difference. For entry error \(e\), a conditional sign \(v\) at measured frequency \(p\) costs at most \(8e(1+|v|)/(p-8e)\). Both contrasts exclude that product. The source displacement itself can still factor from the moving charge. The correlation is between the terminal charge and the electric detector.

This is a finite inverse for functions of a specified shared record. It needs both electric reports and the calibrated turns. There is no joint observation of the sine and cosine settings on one copy. Phases between different terminal positions are invisible to this instrument. The [subregion reconstruction question in AdS/CFT](https://arxiv.org/abs/1411.7041) motivates asking which further operator products can be recovered from each patch separately. Establishing a common encoding of the full fields and their dynamics remains open.

## Precision and independent checks

The following allowances concern the simulated means. They exclude unknown apparatus errors and physical extrapolation.

* Each local proportion uses \(2^{48}\) draws with allowance \(2.5\cdot10^{-7}\), hence twice that error in a signed mean. Four pair readings give a dot product to \(8\cdot10^{-7}\). Eight give the oriented volume to \(1.6\cdot10^{-6}\). In the PV, VX frame \(\sqrt{1-u^2}>.89\) for measured product \(u\), giving less than .000009 per recovered axis component. The single-turn phase has radius .000003. For the short scans propagate the complex error \(r\), including the turn approximation, by \((\arcsin r+3\delta k)/k\). The measured Gram inverse and the geometric series for its perturbation give the coordinate radii. A pair distance costs at most six times that radius plus the measured diameter times \(2\delta G/.105\).
* The joint settings use \(N=2^{58}\) simulated draws in 64 batches. For bounded signs use \(2\cdot10^{-8}\) absolute error. For means that vanish on misses with observed arrival rate \(\hat p\), bound the second moment by \(\hat p+2\cdot10^{-8}\). Bernstein's inequality gives radius \(\sqrt{88(\hat p+2\cdot10^{-8})/N}+176/(3N)+3\cdot10^{-12}\) including probability rounding. Apply this per quadrature and propagate the ratio using the measured denominator minus its radius. For fewer than \(10^5\) scalar means, the union of the Hoeffding and Bernstein sampling exceptions is below \(2\cdot10^{-10}\). Independence between different comparisons is unnecessary for the union bound.
* Set \(\epsilon=2\cdot10^{-8}\). The calibration matrix entry error is \(3\epsilon\). For the numerical left inverse \(L\) the central residual \(\|I-LM\|_\infty\) plus \(27\epsilon\|L\|_\infty\) is below .000005. Both unknown columns have absolute sum at most one. The probability error therefore uses \(6\epsilon\|L\|_\infty\) plus the central residual. The electric error uses \([3(1.42\epsilon+\delta g)/g+3\epsilon]\|L\|_\infty\) plus that residual. Allow a further \(9\cdot6\cdot10^{-9}\) on either column for integration.
* The [independent forward calculation](joint_audit.py) uses a second quadrature from simplex moments. On unchanged source outcomes all 90 bins, including misses, agree within \(2\cdot10^{-9}\) of the simulated frequencies. The exact flux update gives the changed outcomes by a phase shift. For the six-node generating rule use the [joint remainder calculation](joint_passage.md) with at most ten continuous fractions, path drive sum and terminal norm bounded by one each, and \(1+R\) bounding the return prefactor at radius \(R=5\). The resulting absolute integration bound is \(2.64\cdot10^{-9}\) in exact arithmetic. Floating point is checked by the second calculation. The fixed-route ratio cancels the common field integral.

The [Lean file](LightMotion.lean) checks the noncommuting second-order identity, circular and source contrasts, inversion and motion identities. It assumes their mathematical inputs. The model of the apparatus, the numerical simulation and the continuum interpretation require their own evidence.
