# Which field record changes the scale?

**One signed electric change per pulsed seam fixes the
phase correction for that stop.** A separate measurement
is needed for the contrast. The statement concerns the
[specified reader](README.md) with a calibrated controlled
kick, a common zero and a fixed charge reference.

[Field calculation](bath.py) · [Local inversion](read.py) ·
[Exterior bounds](bounds.py) · [Independent matrices](test_radiation.py)

## Where does the phase come from?

Use [the signed field update](../../../../../../../../openwave/row_26/q_action.md).
Orient each seam once. Let C be the oriented face incidence,
A the diagonal face areas, h = 1/3 and κ = 18. Put
B = h A^(−1/2) C and D = BᵀB. Every face has at most
6A boundary seams and each seam touches at most two
faces. The squared difference bound on each seam gives
0 ≤ BBᵀ ≤ 4/3. The same holds for D. Use the independent
[principal oscillator choice](../../../../../../../../openwave/row_26/q_generator.md)
with the calibrated action χ = h/(2κ). On a singular pair
with squared singular value x > 0 its phase ω satisfies

    cos ω = 1−x/2,       ω ∈ (0,π),       sin² ω = x(1−x/4).

The real update on the two coordinates E and A^(−1/2)Φ
is the magnetic kick by −√x E followed by the electric
drift by √x times the new magnetic coordinate. The
positive centred quadratic is χ times the sum of the
two squares less √x times their symmetric product
(the classical mixed term is −√x E Φ/√A). Its equation
of motion generates the centred difference. Multiplying
by ω/sin ω generates the one-write rotation at phase ω.
Quantize each of these oscillators in the declared
regular representation. The vacuum subtraction leaves
energy ω per quantum. A Weyl displacement of the vacuum
adds the classical quadratic evaluated on the displacement,
with that same multiplier. This follows by translating
both coordinates in the quadratic and using zero vacuum
means. No oscillator is assigned to a static label.

Let j have components +1 on AB for addition, −1 on the
other seam for withdrawal or both on the joint transfer.
On delivery apply W = exp(−i s jᵀE). It translates Φ by
−κs Cj. On return apply W†. These are unitary operations
controlled by transfer of one lower, or both transfers
together. Let μ be the spectral measure of D on j and
α = χ(κs/h)². With s = 1/6, α = 3/4. The number of
quanta in the displaced vacuum has mean measure

    dν = α x dμ / sin ω.

Indeed the displacement is purely magnetic, with squared
norm (κs/h)² x dμ on that oscillator. Its principal
energy is ω dν. The kick annihilates the static component
of j. Coherent states have independent Poisson occupations,
by expansion in the normalized number basis. Thus after
t field writes the overlap between a late and early kick is

    F(t) = exp ∫ (exp(−itω)−1) dν.

The charged factor after T comparison intervals is
exp(−i T E₁). The [charge convergence proof](../WORK.md)
applies unchanged between the gates. The gated displacement
has norm one, and the error on each of the finitely many
charged columns still vanishes at fixed T. Here E₁ is
the positive addition, withdrawal or joint cost relative
to a zero store. Signed charge determines the gate.
Both single costs can be positive.

For the bare field kick measure electric means on fresh
copies against parked controls. The recurrence gives

    ΔE(t) = −(κs/h) U_{t−1}(I−D/2) D j,

where U₀ = 1, U₁(z) = 2z and Uₙ(cos ω) = sin((n+1)ω)/sin ω.
Consequently

    arg F(t) = −∫ sin(tω) dν = (s/2) jᵀ ΔE(t)  modulo 2π.

The equality uses 2χκ = h. A centred thermal Gaussian with
occupation n per oscillator changes the real exponent by
a factor 1+2n on each mode. A coherent background can also
change the phase. The measured impulse difference alone
would then be insufficient.

## Why an unseen exterior cannot absorb the entire line

For N = ∫ dν the vacuum return weight is exp(−N). There
is also a positive distribution of energy in additional
quanta. For 0 < ε ≤ 1 the mean number with ω ≤ ε is at most
α μ₀ ε/√(1−ε²/4), since x ≤ ω². In particular these
arbitrarily soft modes cannot extinguish the elastic line.
The bound is uniform over completions preserving the stated
incidence and area inequalities. In the joint spectrum
the no-quantum component has the original threshold. With
any fixed positive conversion between the two frequencies,
positive field energies cannot lower it. The detector
phase calculation needs no such conversion.

Let μₖ = jᵀDᵏj. Read the full differences on the causal
stencil for three field writes after the pulse, including
zeros. With κs/h = 9 they give

    Dj = −ΔE₁/9,
    D²j = (ΔE₂−2ΔE₁)/9,
    D³j = (−ΔE₃+4ΔE₂−5ΔE₁)/9.

All needed face updates are present. Some affected
links reach the rim on the third write. In a completion
retaining these links the opposite exterior faces still
have zero response at that update. For the control that
deletes the links, set their readings to zero in the
inner product. Leaving them in gives a sixth moment too
large by 4.70419 × 10⁻⁷ for withdrawal and the pair.
All five earlier moments agree. Taking mutual inner products recovers moments
through degree six. Each seam is counted once. These exact
mean calculations have no finite count margin. Only the
phase comparison below uses the rounded mean reader.

Jensen with probability x dμ/μ₁ gives
N ≥ α μ₁/√(r(1−r/4)) for r = μ₂/μ₁, since the inverse
square root is convex decreasing and x(1−x/4) is concave.
Cauchy–Schwarz gives N² ≤ α² μ₀ ∫ x/(1−x/4) dμ.
Expand the last integrand as a geometric series through
degree six and add half the last term as an upper tail.
Each successive term has ratio at most 1/3. For principal
work use the same tail bound on the positive series

    ∫ ω dν = α Σ_{k≥0} μ_{k+1} / [(2k+1) binomial(2k,k)].

This follows from the [field resolvent](../../../../../../../../openwave/row_26/q_generator.md).
The centred cost is just α μ₁. The distinction matters
even though both descriptions give the same one-write map.

## What does the switch pay?

Start the target empty of the selected addition and
withdrawal, with the donor configuration complementary
to it. Use the zero store and retain the other filled
seats. In order parked, delivered, the first gate on
the parked input produces (I,W)/√2. The second gate
has rows (I,u W†)/√2 and (W,−u I)/√2 for u = 1 or −i.
Thus the parked probability is

    p = (1 + Re z)/2,       z = u exp(−i T E₁) F(t).

Write L(t) = ∫ ω exp(−itω) dν. The first gate adds E₁/2
to the charged system and L(0)/2 to the field. The
second leaves charged work E₁(1−p) in total. The two
final field contributions with their probabilities included
are [L(0)−Re L(t)]/2 on return and [L(0)−Re(z L(t))]/2
on delivery. Indeed the returned arm contains vacuum
and a displacement by the difference of the two kicks.
The delivered arm contains the two displaced states.
The oscillator energy between coherent states equals
their overlap times the product of their amplitudes,
conjugating the bra, weighted by ω. The second gate pays
each final sum less its first gate contribution. The
[direct number basis check](test_radiation.py) implements
both gates separately and compares all work terms.

Keep charge work per comparison interval and field work
per write separate. In a common energy unit multiply each
by its own calibrated rate. The phase experiment supplies
no ratio of those rates. The switches and preparation
require external control.
