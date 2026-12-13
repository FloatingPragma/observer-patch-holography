# Why the drift and phase responses can agree

**At an exact return, the slope of the mean displacement equals the curvature of the return phase.** This is a kinematic identity for any finite unitary evolution. Agreement alone cannot establish a rest energy or show that the kicked preparation stays on a particular dispersion branch.

Let X be the Hermitian position readout. On fresh copies give the normalized preparation ψ a phase kick ψₖ = exp(ikX)ψ. Evolve by a fixed unitary U covering the entire chosen delay. Write brackets for expectation on ψₖ and define

    D = U† X U − X,     v(k) = ⟨D⟩,
    A(k) = ⟨U⟩,         q(k) = −arg A(k).

Thus v is the difference of two position means and q uses a coherent return comparison against the same kicked preparation. Take a smooth local phase wherever A is nonzero. To compare per sweep, divide both quantities by the same number of sweeps.

For any fixed B, differentiation gives ⟨B⟩′ = i⟨[B,X]⟩. Since [U,X] = −UD, put L = [D,X] − D² and obtain

    A′ = −i⟨UD⟩,     A″ = ⟨UL⟩,
    q′ = Re C,        q″ = −Im(⟨UL⟩/A + C²),     C = ⟨UD⟩/A.

If |A| = 1 at the comparison point, then Uψₖ = Aψₖ and ⟨UB⟩/A = ⟨B⟩ for every B there. Consequently C = v is real. The D² term is real as well, giving

    q″ = −Im ⟨[D,X]⟩ = i⟨[D,X]⟩ = v′.

For imperfect return let r = √(1−|A|²)/|A| and σ(B) = ‖(B−⟨B⟩)ψₖ‖. Project U†ψₖ perpendicular to ψₖ and apply Cauchy to obtain |⟨UB⟩/A−⟨B⟩| ≤ r σ(B). Hence

    |q″−v′| ≤ r σ(L) + 2|v| r σ(D) + r² σ(D)².

In the [before and after collision comparison](after_kick.md), use X = (x+y)/4 − 50 in cells. For the gap-selected outgoing packet normalize by the square root of its pass probability and keep the stored third address as an untouched register on both arms. The identity concerns derivatives at a point. The measured opposite kicks give finite differences, with additional dependence on pitch and delay.
