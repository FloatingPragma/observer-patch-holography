# A late receiver can recover a bit from two matched fields

One sender chooses a bit. A paired receiver compares the two outgoing fields once after a fixed budget of 1,280 appointments and any additional **common** free wait. With coherent control of which copy takes a trip, the receiver is right with probability **at least 99.02% for either choice**. It gets no record of the trip, sender's signs or stopping time. A receiver with either entire field alone falls short of 99% even if told the age, on this encoding and ground preparation.

[Question before readout](DESIGN.md) · [Timing and tolerance choice](READOUT.md) · [Readings](readings.json) · [Single-copy proof](ACCESS.md) · [Scalar Lean checks](Exchange.lean)

The comparison tests the write and access premises of the [public record theorem](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex). The threshold here permits error. This is a commissioned two-copy comparison on the declared quantum step. The power to make the joint measurement and continue writing is supplied. The test gives no horizon area. [A static proof of Λ](../static_cap/README.md) can bypass information capacity entirely if the area comparison is made.

## Three local electric readings fix a phase

Use [the same two-cut survey](../quantum_words/README.md) of 378 owners from release `20261203-electric-seams-v1`. The Level 202 manifest SHA-256 values are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at 7,904. The release fixes the enrolled chart. All observations below are simulated comparisons or their finite consequences. The archive contains no joint field receiver.

Holders 1597150784 and 1597150787 exchange the prepared stocks and compare the signed electric change against an idle reference. The booked forward and inverse operations both have unit amplitude. Keeping the charge across the seam for zero, one or two free steps gives 3, 5/2 and 17/9 in electric thirds at the sender and their negatives at the other end. Each reading uses a fresh preparation. These are mean differences on identical static Gauss backgrounds. [The calculation](measure.py) replays the real-valued Collider step and a separate rational recurrence.

Let C be oriented seam by face incidence, A the diagonal of face areas and p the impulse of three on this seam. At step h = 1/3 the free map F sends Φ to Φ′ = Φ − h CᵀE and E to E′ = E + h C A⁻¹Φ′. In transverse coordinates E = Cq the symplectic form is Ω((q,Φ),(r,Ψ)) = q·Ψ − Φ·r. Use the transverse projection P of the impulse at zero Φ. Any longitudinal part remains constant and cancels on undo.

An attempt takes the charge out, waits d steps, restores it and takes one more free step. Thus m = d+1 and the displacement at the end is x = F(Fᵈ−I)P. The partner copy runs idle for m. The order of successive displacements is measured by

    σ = Ω(x,Fᵐx)/κ = h/κ [Σ(t=m to m+d−1) p·Eₜ − Σ(t=m−d to m−1) p·Eₜ],    κ = 18.

Indeed g(t) = Ω(P,FᵗP) has increment −h p·Eₜ after the constant longitudinal term is removed. Symplectic invariance gives 2g(m)−g(m+d)−g(m−d), cancelling that term. Direct propagation of the returned coordinates checks the same result for d from 0 to 3. The latest return uses a polynomial of degree seven in C A⁻¹ Cᵀ. Between the incident faces this takes at most six face moves. Both faces are within one layer of the chosen origin. Leaving the four surveyed layers and returning would take at least eight moves. All completions with the same incidence and step give the same phase.

With d=0 the write disappears. With d=1 the phase is (17/9−5/2)/18 = **−11/324 radians**. On fresh matched ground copies take the first trip in a known copy, then interfere the two choices of the second trip. The relative displacement has contrast exp(−μ) exp(∓iσ) by the Weyl product, with μ the one-trip squared amplitude. Switching the first copy reverses its imaginary part. The [moment bounds](ACCESS.md) give μ ≤ 1/24, so the absolute imaginary contrast exceeds .0299. This quadrature comparison is an independent prediction on Level 202. The complete small sphere below checks the sign rule directly.

## Which result does the receiver read?

Prepare two matched fields with known even exchange sign, for example their stationary grounds. On a one, use a fresh balanced control at each attempt to choose coherently which copy makes the trip. At its end the stocks, reference and apparatus must agree in both alternatives. Erase all which-copy information and read the control in the sum and difference basis. The sender parks both copies after the first minus, using idle steps for every remaining appointment. A zero parks for the whole budget. No blank positions, timing information or control outcomes pass to the receiver.

After the common free part the two sign operations on the fields are

    K±(x) = [D(x) ⊗ I ± I ⊗ D(x)]/2.

Here D is the displacement of the declared [quantized step](../quantum_words/README.md#A-single-unknown-field-copy). These are a complete measurement since Σ K†K = I. Interchanging the copies commutes with the plus operation and anticommutes with the minus operation. The receiver measures this exchange sign with a controlled interchange of **all** the output modes, reading odd as one. Each minus toggles the sign exactly. Every identical subsequent free evolution on the copies preserves it. A one fails precisely when all sender signs are plus. This use of joint access is stronger than the local electric calibration.

## Why repeated attempts work without fresh fields

Move the two common free steps of the second attempt to the beginning of a pair, conjugating the first displacement to y = Fᵐx. Put U = D(y) ⊗ D(−y) and V = D(x) ⊗ D(−x). The Weyl relation on each copy gives UV = exp(±2iσ) VU. The argument works for any input, including one entangled with a previous record by adjoining an untouched reference.

Let p and q here denote the norms lost to the first minus and to plus then minus. Write ξ for the first plus vector and L = ‖ξ‖² = 1−p². The two-plus probability is L−q². We have ‖(I−U)ξ‖/2 ≤ p because K₊(y) is a contraction commuting with U and K₋(y) is (U−I)/2 times a commuting unitary. Also ‖(I−V)ξ‖/2 = q. For L positive let a,b be the means of U,V on ξ/√L and u,v their moduli. Expanding the squared norms gives

    L(1−u) ≤ 2p²,       L(1−v) ≤ 2q².

Cauchy applied to the centered operators bounds both |〈UV〉−ab| and |〈VU〉−ab| by √((1−u²)(1−v²)). Subtracting with the commutation phase and putting w = |sin σ| gives

    w Luv ≤ L √((1−u²)(1−v²)) ≤ 4pq.
    Luv ≥ L−2(p²+q²) ≥ 1−3(p²+q²).

It follows that p²+q² ≥ w/(2+3w), also immediate for L=0. The rational sine bound gives w > .03394. At the reserved floor .03, two plus signs therefore have conditional probability at most 206/209 **after any surviving history**. Multiplying 320 such bounds gives failure ≤ .0097881128. A total additional probability error up to .0002 across the entire protocol would still meet 99%. No such apparatus precision is established here. The [Lean file](Exchange.lean) checks the phase arithmetic, scalar implication, induction and final single-copy contradiction. The field and detector arguments are informal.

## Controls and what the observer can keep

* The complete Level 1 pilot uses manifest SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. On all three strict seams the program sums the coherent histories through four attempts and evaluates exchange directly. Every first minus gives odd even after 100 more common periods. The cumulative minus probabilities are .01957, .03216 and .03671. This checks the mechanism at short duration. The reliability guarantee uses the **Level 202** phase.
* Waiting one extra period on just one output reduces first-minus odd probabilities to .4621–.5385 on the pilot. Recording which copy moved and discarding the record leaves a mixture of coherent products on the ground preparation. Each has odd probability (1−|overlap|²)/2 ≤ 1/2. This control tests this decoder. [Removing either field](ACCESS.md) on Level 202 defeats **every** single-copy measurement at 99% for this code.
* Suppose a receiver can preserve each sign with a nondestructive comparison at fixed word boundaries. The sender knows the actual sign even on failure and can park for an equal target or toggle for the opposite target. Each history is already in its measured sign sector. The pair estimate works again on these very same fields without reset. For N = 20 × 4²⁰² take k = ceil(.59 × 2N) letters, 20,100 pairs per letter. The union bound k(206/209)²⁰¹⁰⁰ is below .000603 for any message. The k retained signs then convey k ln 2 nats, exceeding even **two** nominal quarter areas 2N × 1.6309682414/4. This is the exact alphabet size 2ᵏ at 99% for a signs-only transcript. Each message with success over half needs at least one output assigned to it with probability over half. No two messages can share that output.
* With only the last sign available the same argument permits just two messages. The longer result consumes 80,400 k local appointments, coherent controls, continuing field access and a memory of k signs. It far exceeds the [tested serial renewal allowance](../charge_routes/LIFETIME.md). The comparison counts those supplied records explicitly. It gives neither a zero-error alphabet nor an entitlement to such a memory within the horizon of observer 0. The [clock](../../../CLOCKS.md) counts booked comparisons, with no conversion to cosmic seconds.

## Reproduction

From the research repository with its sibling Collider checkout and scientific Python environment, run the commands below. Set OPH_COLLIDER to the Collider checkout if it is elsewhere. The replay checks the survey, engine hashes, complete small pilot and rational bounds.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.exchange_bit
d=model/candidate_laws/reciprocal_seam/openwave/row_28/exchange_bit
python3 -B -m "$m.measure" | diff - "$d/readings.json"
python3 -B -m unittest "$m.test_exchange"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Exchange.lean")
~~~
