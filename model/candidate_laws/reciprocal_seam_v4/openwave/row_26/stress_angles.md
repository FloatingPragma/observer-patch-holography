# Reading the directional stress with two tag rotations

**All eight receiver settings can use the same angular gain.** A pulse alone gives zero directional sensitivity at the reference. On a one-contact route the sender can replace one third of those pulses by fresh tags, forgetting the choice. The measured *relative* angular area then has the same first variation as on a two-contact route. This gives a directional alternative to the [single joint record](word_trace.md), which measures the trace.

[Replay](stress_angles.py) · [Slopes](stress_angles.json) · [Checks](test_stress_angles.py) · [Routes and weights](contact_tensor.md) · [Two tag rotations](word_angles.md)

## 2a · One comparison per trial

Use the same Level 4 release, clock reference, fixed exterior and agreed A origin as in the [eight local tests](contact_tensor.md). Slots 1,2 use 290→291 and 4,6 use 483→481 across A. Slot 7 runs A, then 480→483 across B. Slots 3,5,8 send 483→290, 291→481 and 481→480 respectively over two visits. Use fresh copies. These are simulated follow-ups with calibrated single-site addressing, common colour bases and supplied signal preparation.

Use the [anchor x and two transverse axes](word_angles.md), taking independent copies for each input axis a and output axis b. At the receiver compare the probabilities of (x+b)/√2 and (x−b)/√2, retaining the third answer. J is the derivative of **half** this imbalance in each input rotation at zero.

* On two-contact paths replace the sender by cos θ x + sin θ a, as before.
* On one-contact paths make that replacement with probability r = 1/3. Otherwise leave the sender in place and apply the [negative phase](../row_27/port_pulse.md) −π/6 on the ray cos θ x − sin θ a. Forget the choice before comparing frequencies. Include the other cyclic orientation of the frame with equal probability, exchanging next and previous before multiplying the second axis by i.

For both signs of θ take the imbalance difference divided by 2 sin(2θ), called C(θ). The one-contact probabilities are at most quadratic in the tilted projector, so C is affine in cos(2θ). Hence J = 2C(π/6) − C(π/4). A fresh tag alone gives C independent of θ.

On the reference each relevant incident pair is I/9. A pulse leaves it unchanged at every tilt. A reset followed by one balanced turn gives J = I/2. Thus the pooled one-contact reference is jI with j = r/2. Two contacts give j = 1/4. Measure the mean relative area W = mean j²/|det J| over the specified frames. Use the derivative at the nonsingular reference. With g the mean of half the traces, δW = −2δg/j. A comparison in unnormalized area units would require separate conversions.

## Why exactly one third?

Write P for the odd projector and p for its mean in a slot. The two-contact comparison gives δg = 3δp/8. For a one-contact signal the mean half-trace effects for the reset and pulse branches are

    I/2,       3(P−I/3)/8.

For the reset, the first term comes from half transfer. The commutator with the receiver marginal vanishes in a diagonal input–output comparison. For the pulse, write S for swap, D = |x⟩⟨a| + |a⟩⟨x|, U = D⊗I, Z = I⊗D. Pull the receiver imbalance back across the balanced turn to B = (U+Z+i(U−Z)S)/2. Put Y = I⊗|x⟩⟨x|. The negative phase acts by I + (exp(−iπ/6)−1)Y, with Y′ = −Z. Differentiating the half imbalance gives

    −i[Z,B]/4 + (1−cos(π/6)) ({Z,B}−2ZBY−2YBZ)/2.

The two orientations pair each D with the same axis up to sign and opposite anchor. Their mean Y is Z²/2. With H = I−Z² the braces and remaining two terms average to ZBH+HBZ = i[H,S]/2. This vanishes on averaging all axes since mean H = I/3. The same cancellation works directly at θ = π/4, with either orientation alone, since the opposite tilted projectors then sum to Z² on the sender. Thus that single angle suffices for **the averaged slope**.

The commutator contributes −(U−Z)²S/8. The [four bases](word_angles.md) give mean D² = 2I/3 and mean D⊗D = (S−I/3)/4. Substitution gives the stated pulse effect. Thus the short slope is −3(1−r)δp/(2r). Matching the long slope −3δp forces r = 1/3 in this two-branch class. No trial entropy or fitted strength enters the choice.

## Held directional test and limits

With the same nonnegative [ticket weights](contact_tensor.md) including skips, the previous gain ln(2)/12 nats per relative area unit gives

    −ln(2) δW_weighted / 12 = δH_ticket
        = ln(2)/2400 Σᵢ wᵢ δ[(Eᵢ−2vFᵢ+v²Sᵢ)/(1−v²)].

This holds for arbitrary input variations in the five-holder colour guide. The **outer** entropy predictions for minus less plus are .00093864 at +3/5 and .01501819 at −3/5. An unread mark gives the midpoint. The checks also use a complex input on all 243 words. Taking π/4 on both route lengths, absolute probability error ε costs at most 2ε on each diagonal entry, hence 24ε per relative slope for exact reference and settings. The predicted two-launch contrast costs at most 4 ln(2) ε nats. At ε = .0001 this is below the smaller signal. This assumes the calibrated channel form and concerns the averaged slope alone.

**Controls.** Dropping the second orientation from the *derivative* changes the short slope on |01⟩ by more than .077. The [hidden perturbations](word_angles.md) on 291–290 leave that slot's odd rate unchanged but both raise the finite short W by about 1.977 × 10⁻⁷. Thus this construction does not automatically measure a finite geometric area. A pulse without resets has no invertible reference at all.

**2b · Scope.** The input angle is a colour rotation. The lottery, directions and weights are choices of measurement. The comparison tests the normalized response of each receiver on the same source. It leaves the spatial interpretation of those planes, the joint regional register, the physical action variation and fixed proper volumes open under [G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.stress_angles"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_stress_angles"
~~~
