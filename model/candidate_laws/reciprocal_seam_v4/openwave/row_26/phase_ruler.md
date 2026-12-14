# Can a colour oscillation resolve a change in range inside one clock bin?

**A changed appointment shifts the measured oscillation by a full sweep. Changing the source leaves its phase fixed.** The reason is a symmetry of the two contacts. Treating this oscillation as a direct optical delay would disagree with **both** proposed area readings. This comparison cannot select between them.

[Rates](phase_ruler.json) · [Calculation](phase_ruler.py) · [Checks](test_phase_ruler.py) · [Two proposed calibrations](product_zero.md)

## Mark one colour without replacing it

Use the same simulated Level 1 path 0–16–12, the [reference and uniform launches](finite_surplus.md#two-readings) and fixed exterior. The receipt pins the release, archive and manifest. Each participant counts continuing records from the agreed release. A visits 16–12 then B visits 0–16. Two visits make one sweep.

1. At launch 0 puts phase −i, 1 or +i on one ordinary colour. This supplied operation preserves charge and leaves no record of whether that colour was present. On fresh copies at each chosen stop, 0 or 12 tests for that colour. Repeat with 12 sending. Keep every trial. The unmarked rate is 1/3 throughout.
2. Take half the +i minus −i rate. At full sweeps n=0,…,7 recover the complex coefficients Z in the real signal Σ 2 Re[Z exp(−iωn)]. Hold out sweeps 8 and 9. The frequencies per sweep are θ=arcsin(3/4), π−θ and π−2θ, fixed by the calibrated contacts.
3. At ω=π−θ divide the received coefficient by the one at the sender, then multiply these ratios for the two senders. This cancels the choice of the two endpoint phase origins. It does not require a shared time zero across preparations.

The four banks in the receipt run 0→0, 0→12, 12→12, 12→0, with columns in the phase order above. On the reference all four magnitudes are .011977. On the uniform launch they are .002658. The individual ratios are exp(+iω/2) and exp(−iω/2) on **both** launches. Their product is one.

**Control.** On the same uniform launch let the alternating appointments start with B. The cross response from 0 now appears at sweep one instead of two. Its entire sequence advances by one sweep, multiplying the coefficient by exp(−iω). A completely mixed launch on all 27 words is blind to this reader.

## Why this happens

Write P for the colour test at 0. Remove the common phase on a sweep. Let T exchange the two endpoint positions after the A visit, with its overall phase fixed on the fully symmetric branch. This permutation is an algebraic comparison, not an extra physical visit. Then T² is the sweep and the colour test at 12 is T P T†. On the symmetric, low, high and alternating subspaces the respective eigenvalues of T are

    1, −exp(−iθ/2), exp(−i(π−θ)/2), i.

These follow by multiplying the two swap matrices on the [sweep projectors](../consensus/duration_source.md). A local colour test has no matrix elements between symmetric and alternating triples because it commutes with exchange of the two other holders. The alternating branch must still be included after a mark.

Half the signed pulse difference is exactly i[P,ρ] on launch ρ. For a stationary branch mixture a positive-frequency coefficient is a sum over ordered pairs of sweep lines l,h separated by that angle. Each term is i times the per-word population difference times tr(Πₗ P_receiver Πₕ P_sender). Replacing P at the receiver by T P T† multiplies it by tₗ conjugate(tₕ). At π−θ this is exp(iω/2) for both contributing pairs. Exchanging sender and receiver conjugates this factor. Thus even an exact phase reading can be locked to the appointment order. In fact for a closed stationary system with these paired pulse and test operators, swapping the two tests takes the coefficient to minus its complex conjugate by cyclicity of trace. Whenever defined, the product divided by both self-responses is therefore real. Here the mirror identity also fixes the magnitude and **each separate phase**.

## One failed optical identification

Suppose instead that the change in the product phase tracks **only** the change in radial round-trip flight F, with known positive carrier ω/2 per rim tick, fixed delays, unchanged phase response of the rest of the apparatus and no interfering paths. The calibrated carrier branch and its clock conversion are additional premises. A stationary line measured on copies supplies neither.

Allow 10⁻⁶ absolute error per rate. The sum of the column lengths of the two relevant rows of the inverse by least squares is below 1.01. Thus the coefficient errors are below 1.01×10⁻⁶. A disk of radius ε around a coefficient of magnitude m permits angular error arcsin(ε/m). Summing for four coefficients on each preparation gives less than .00187 radians. Under the [echo assumptions](echo_energy.md), both flights are between zero and five ticks. Even allowing these errors a full turn would require over five ticks. Therefore the optical identification would give |ΔF| < .00163 ticks.

On the other hand require matched proper volumes, a flat reference, increasing area radius, nonnegative enclosed mass and maximal lapse at the rim. The [radial inequality](prompt_balance.md#one-held-test-with-a-ruler-or-clock) gives F/F★ ≥ (2k+k⁻²)/3 for radius ratio k. If either reading is proportional to proper area without offset, at ±.0003 per first-arrival contrast,

* the reciprocal gives k²=C★/C and F/F★ > 1.00483,
* the product rule gives k²=log C/log C★ and F/F★ > 1.00214.

Even the second requires ΔF > .00428 when the flat extra delay is at most two ticks, so F★>2. The contradiction tests the joint identifications. The pole phase belongs to a closed, repeatedly exchanging system. Any inference about optical travel still requires an independent path and calibration.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.phase_ruler"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_phase_ruler"
~~~
