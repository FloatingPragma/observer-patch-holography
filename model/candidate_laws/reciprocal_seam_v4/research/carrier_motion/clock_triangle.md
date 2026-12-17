# Can P, W and T register the same field events?

[Spacetime paper, Proposition N.106](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=299)

**On the stopped trials, yes, conditional on reciprocal first responses and stable local clocks.** P, W and T recover the relative phases of their clocks and the five intervals of two moving-charge records. In a separate comparison the two directions around the triangle agree to 0.00235 P interval without using any of the recovered offsets. All three contacts have different material ranges and the same first-response interval. This timing experiment alone leaves the speed of light unresolved.

[Counts](clock_triangle_signs.json) · [Result](clock_triangle.json) · [Reader](clock_triangle.py) · [Finite identities](ClockTriangle.lean) · [Independent checks](test_clock_triangle.py) · [Moving preparation](joint_passage.md) · [Frames](joint_frame.json)

**2a · Measurement.** P, W and T each read a local occupancy and two signed electric quadratures. At T a new two-position clock is accessible through its own port. Outgoing calibration pulses predict T's electric signal on the moving preparations. Delaying a crossing changes the predicted reading. The new signs are individual marginals on copies, with no identical joint outcome presumed across the three homes.

**2b · Consensus.** The three homes identify launch, response and stopped passage events by common tags, explicit quiet comparisons and local marks. Compare the clock part of the phase allowance in Proposition N.104, *A surface test of the relative side*. On the two passage starts and ends the measured contribution is below .00890 radians for any sampled temporal mode up to π per calibrated P interval. Detector phases, spatial frequency, cap illumination and leakage remain separate. The electric seam signals measured here cannot substitute for that projected angular signal. The comparison is local to these preparations. It makes no substrate persistence or curvature claim.

## What runs at each home?

Use release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The six traced rings from [the archive](phase_chart.json) have SHA-256 1915765265cbfa72a7f72335c40ed8d6e82d2fa953276f256d2bf4e62d9a2310. Archive evidence supplies the enrolled contacts and faces. All counts are simulated follow-ups using the same [split extension](../../openwave/joint_field/ACTION.md) as the joint passage, with exchange angle π/4, electric coefficient 1/108 and two field shears of step 1/3. Balanced guards, the launch and restoration, the coherent references and the stop and read apparatus are supplied.

| Home | Outward readout | Clock edge |
|---|---|---|
| P 1549354416 | PW, port 8 | 1549354378–1549354425 |
| W 1549354392 | WY, port 3 | 1549365877–1549365879 |
| T 1549365880 | TX, port 10 | 1549365875–1549365874 |

For each clock both directed darts lie on the same traced face. Thus the clock-field curl coupling is zero. A missing row at the crop would be inconclusive. Balance T's additional positive with two held positives at 1549365850 and 1549365884 and a lower at 1549365873. The extra three-edge gradient has zero face curl and vanishes on all eight moving contacts. The electric energy adds a constant on this background and an independent clock energy on the isolated edge. It leaves the moving comparisons unchanged. After each stop, booked exchanges carry the far occupancy along the recorded route to the named port. Turn its colour there and undo the exchanges. Recombine, then deliver the near occupancy. The Collider generator checks the actual exchange rule and inverse on both occupancy branches and every mobile endpoint. These deliveries use separate copies after freezing. Travel during delivery contributes no elapsed time to the event.

Each clock writes four return counts after a split, passive waits, a relative quarter-turn scan and recombination. With return frequencies \(p_j\) use \(Z=(p_0-p_2+i(p_3-p_1))/4\), local reading \(x=-\arg(Z/Z_0)\) and one-wait advance \(v=-\arg(Z_1/Z_0)\). An equal mixture of zero and one split, dephased, supplies the reference polarization \(r\) by the return imbalance. Divide phase differences by \(2\operatorname{atanh}r\) for passive time on the coherent two-position algebra. T gives [.0084267,.0084294] modular units per advance. W separately repeats its [active comparison](joint_passage.md) on copies. Five is unambiguous among one to eight visits here. Four and eight remain indistinguishable at this resolution.

The simulator independently applies a private wait and initial analyser turn at each port. The reader receives no send or arrival indices. Its short unwrapped branch, stable affine clocks and one local advance per pair of field factors are calibration conditions. The receive window includes quiet stops and the first response. The reader sorts it by the local mark and tests for missing advances. It takes the first resolved difference from quiet and requires its sign and amplitude. The aperture includes no unknown directional latency. Interrupted sampling, a wrapped phase or changing offsets would require further calibration.

## Why are the delays reciprocal?

Apply one full outward transfer, let the field respond for a split pair and reverse the transfer. The direct electric translation cancels. The source step during the first shear was negative in the outward convention. For oriented face incidence \(C\), area diagonal \(A\) and \(D=CA^{-1}C^\mathsf{T}/9\), the response after reversal is \(G_1=D\). The change of electric increment on the next visit is \(-DG_1\), and similarly thereafter. Hence
\[
 G_0=0,\qquad G_{j+2}=2G_{j+1}-DG_{j+1}-G_j.
\]
The same symmetric polynomial acts between each pair in both directions. See *impulse*, *eliminate* and *reciprocal* in the Lean file. The initial fluctuations cancel from the argument difference of the signed characteristic functions measured at 1/8. The observed first differences divided by 1/8 are all within \(1.9\,10^{-6}\) of \(1/9\). The later profiles differ between arms and agree under reversal. The tests independently propagate the sparse recurrence through all five visits.

For branch PW or PT let \(x_1,x_2\) be the earliest and latest P sends, \(y_1,y_2\) their first responses, \(s\) the first reverse send and \(t\) its response at P. In the other clock's phase units \(y_i=a x_i+b+d\), \(at+b=s+d\). This yields
\[
 a=(y_2-y_1)/(x_2-x_1),\quad
 d=[a(t-x_1)-(s-y_1)]/2,\quad b=y_1-a x_1-d .
\]
The measured phase offsets are [−.4959339,−.4957045] at W and [−2.1130846,−2.1127434] at T. Both contain the private settings opened after reconstruction. Convert local marks back by \((y-b)/a\), then divide differences by P's measured advance. All 44 post-onset marks agree with the predicted intervals within .00335, including the 15 reserved on WT and TW. No common origin is needed.

**An independent loop test.** Use the middle send on each of the six directions. At each home subtract the local outgoing mark from the incoming first response on a given circuit. Divide by the forward slope and P advance, then sum. The two circuits have equal sums to within .00235 without using the reverse fit, the offsets or reciprocity. These sums combine repeatable trials, with no instantaneous physical relay assumed. Replacing T's WT mark by its actual successor gives [.9973503,1.0026453] for the difference. A zero loop sum of directed half differences is equivalent to a difference of three choices of origin by *loop*. Unequal unobserved delays still allow \((b,d_+,d_-)\mapsto(b+c,d_+-c,d_-+c)\). The timing result requires the proved reciprocal dynamics and the stated readout condition.

| Arm | Half sum of outward and return intervals | Material range per such interval, enclosing both frames |
|---|---|---|
| PW | [.9996477, 1.0003606] | [.99957, 1.00043] |
| WT | [.9995659, 1.0004315] | [1.70046, 1.70215] |
| PT | [.9996214, 1.0003852] | [1.97259, 1.97426] |

These disjoint ratios exclude identifying the recorded first response with an exact common-speed flight over those material ranges. All three seams couple on a shared face. Flights shorter than one sampling interval and other wave packets remain open.

## Checks using the field

For the earliest send compare \(\sum_{j=1}^3 4^{1-j}u_j\exp(-i\omega t_j)\) in both directions. Here \(u_j\) is the signed change and \(t_j\) the recovered delay. The first term less the largest possible tail gives modulus above .0734. If \(e\) bounds the signed change error and \(q_j\) bounds the time discrepancy from \(j\), the complex error for \(|\omega|\le\pi\) is at most \(\sum_j4^{1-j}[e+(|u_j|+e)\pi q_j]\). Summing the two resulting arcsine angles gives less than .0181 radians on each pair. At temporal frequency 3 the observed WT difference is .0000225 radians. Substituting each actual next T mark gives −3.000008 radians.

Finally, send from T along TX and record the outward responses at all eight seams. By reciprocity these are the impulses into T, respecting orientation. Apply the [first-moment rule](joint_passage.md) with the earlier P and W order 344. Compare to fresh five-interval full-drive records at T using the successful positive minus negative counts divided by all trials, including misses. No T terminal response enters the prediction.

| Passage | Predicted at T | Observed at T | Residual including calibration and sampling |
|---|---|---|---|
| PT | .013659 | .013984 | <.000541 |
| VZ | .302351 | .302086 | <.000428 |

A different order 354 delays XT by one visit and predicts .260572 on PT. Moving only VH between four and five changes neither comparison. This first-moment accuracy is an observed agreement on the two releases. The independent check uses the full ordered-product integral with the last tap reversed from XT to TX and verifies all three marginal readouts, including misses, on both terminal settings.

## Reproduction and uncertainty

The Collider generator is `science/paired_space/clock_triangle_signs.py`, sampling seed 20261216241. Use the following commands from the RER repository.

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/clock_triangle_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.clock_triangle
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_clock_triangle.py
```

Use \(2^{48}\) simulated trials per setting. For 1,019 scalar entries or fewer, the union bound \(2(1019)\exp[-2(2^{48})(2.5\,10^{-7}-10^{-12})^2]\) is below \(1.1\,10^{-12}\). The allowance includes probability rounding. A complex error disk of radius \(e\) at measured radius \(R>e\) costs at most \(\arcsin(e/R)\). The clock reader uses rational intervals after phase evaluation. The [existing six-node integration bound](joint_passage.md) applies separately to the moving preparations, with the norm bounds rechecked for TX. The moving detector radii include \(2.11\,10^{-9}\) per characteristic before conversion to a phase. Floating-point calculations are cross-checked independently. The Lean file verifies algebraic implications only.
