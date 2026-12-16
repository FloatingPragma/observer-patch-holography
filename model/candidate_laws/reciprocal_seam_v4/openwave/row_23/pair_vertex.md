# What leaves the charged pair when the pitch changes?

**The power missed by the two selected branches nearly quadruples when the transfer doubles. Even allowing a different scalar gain at each pitch cannot explain all the readings.** The same electric coefficient 1/108 predicts the held transfers. A shorter preparation reduces the loss by almost a factor of ten.

[Terminal probabilities](pair_vertex.json) · [Replay](pair_vertex.py) · [Independent tests](test_pair_vertex.py) · [Charge calibration](scale_action.md) · [Two free lines](../rest_reference/branch_ratio.md)

## 2a · Measure the response without the electric test

Use [entry 1235](../rest_reference/spatial_inputs.json), Level 202 r13952, seed 2026120202, shot 0, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. These are simulated follow-ups. Keep one lower, one neutral upper, both orders and their electric writes. Seat 4 is 1370899719. With 5 it forms cell 0. Seats 2,3 and 6,7 form cells −1,+1.

At K=π±q take the [two free profiles](../rest_reference/branch_ratio.md#1--2a--why-these-are-the-same-two-lines) in order of frequency. Retain the lower parity and signed upper separation within each profile. Use two apertures.

* **212 seats.** On the supplied continuation use both lines through separation 96. The two lower-frequency settings have equal frequency by reflection, as do the two higher ones.
* **Eight registered seats.** In each profile keep the upper only in the lower's cell or the one immediately left. Orthonormalize the two columns in order, as for the full profiles. This is a distinct short preparation without an eigenmode claim.

Let A,B be the two column frames at +q,−q. To compare one column of each, translate both across the three cells j with phases exp(iKj). Weight the cells by (1,√h,1)/√(2+h), h=2 cos(2q), and reverse the middle sign for B. The resulting packets are orthogonal regardless of their internal overlap because 2 cos(2q)−h=0. Launch their equal superposition with B phase z=1,i,−1,−i. On fresh copies ask for the lower at release. Let pⱼ(z) be the sum of the two exclusive rates in cell j over all attempts. Then

    M = A†B,   Mᵢₗ = −(2+h) Σ conjugate(z) p₀(z)/(2h),
    exp(−2iq) Mᵢₗ = (2+h) Σ conjugate(z) p₁(z)/2.

Thus the neighbouring site pair checks the transfer phase. No overlap is used to normalize the launch.

## 2a · Predict one independent electric comparison

Use uniform three-cell weights and no reversed middle sign. At release subtract n=±1 or ±2 from the fields on links 3 and 5, indexed from 0. Supply compensating exterior readings and keep them fixed within each preparation. These links wait on the first matching. Moving the lower past one changes that link's reading by 3. For a price χE² the change in the price difference is −6χn. Hence the first write differs from the bare one by exp(iκj), κ=6χn, up to a constant. All active turns, including the shared contact, preserve j.

For each B input, after one continuing write test the two orthogonal bare first-write outputs of A, with the matching shifted electric records. This supplied coherent analyser uses the same word phases in both settings. Retain misses. The first factor below is also measurable directly with the lower alone, starting it at the first seat in each cell.

    Dₙ = [(1+2 cos(κ−2q))/3]²,        Pr(i from l) = Dₙ |Mᵢₗ|².

Using χ from the earlier sharp terminal calibration, all 128 held pair probabilities agree within 10⁻¹⁰. The eight-seat calculation uses the full 56-word registered generator.

| Field | q | Mean power lost, 212 | Mean power lost, 8 | Two retained powers, 212 |
|---:|---:|---:|---:|---:|
| −1 | .03 | .00199534 | .00020926 | .998287, .997723 |
| −1 | .06 | .00796971 | .00083651 | .993240, .990821 |
| 0 | .03 | .00218338 | .00021526 | .998647, .996986 |
| 0 | .06 | .00887635 | .00086278 | .994741, .987506 |

The powers are squared singular values of M. Independent changes of the two bases preserve them. They differ by more than .0004 in every panel, ruling out a scalar times a unitary on these two channels. The mean loss L=1−tr(M†M)/2 is zero at q=0. It measures the part of a cell phase translation outside the target plane, after removing the three-cell window.

Even rephasing each configuration separately cannot close the plane. For the two equal mixtures measure sharp joint position probabilities pᵢ,rᵢ at launch and put B₀=Σ√(pᵢrᵢ). By summing rank-one rows, the sum of singular values after any diagonal phase is at most 2B₀. Each is at most one, so for B₀≥½, L≥2B₀(1−B₀). The bound exceeds .0002 in all four long panels.

For the exact repeated lines, L=‖AA†−BB†‖²_HS/4 is real analytic through q=0 by isolation. The [open residuals](../rest_reference/test_branch_ratio.py) below 10⁻¹⁰ and chord distance above .02 to the rest at the measured nodes imply each trial has norm below 10⁻⁸ outside its line. This changes L by less than 10⁻⁶. Consequently the loss cannot vanish on a nonempty interval around zero and then turn on at a positive threshold, despite the nonzero rest split.

## Which coefficient changes?

Let Tₙ sum all four held probabilities. For n positive put R=√(Tₙ/T₋ₙ). Even an unknown common gain cancels.

    (R−1)/(R+1) = 2 sin κ sin(2q)/(1+2 cos κ cos(2q)).

On 0≤κ≤.2 the derivative exceeds .038. The two pitches and both doses separately recover χ=κ/(6n)=.00925926. For a counterfactual price add 1/18 per link at |E|=5. This leaves the free profiles and unit-dose results unchanged. On the eight seats at f=0, dose two now gives apparent coefficients .00622731 and .00889787. The amplitude control matters.

With exact supplied settings and 10⁻⁷ absolute error per rate, each M entry costs below 5 × 10⁻⁷, each retained power below 3 × 10⁻⁶ in error. The registered T values exceed 1.91. The log ratio then costs below 5 × 10⁻⁷, giving χ error below 10⁻⁶ by the derivative bound. Detector drift between signs or configuration-dependent analyser phases require separate calibration.

These are cell phases and prescribed electric doses. The varying projected interaction follows from the prepared pair and its selected outputs. It establishes neither a universal running electric strength nor an onset from the lightest charged excitation.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.pair_vertex"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_vertex"
~~~
