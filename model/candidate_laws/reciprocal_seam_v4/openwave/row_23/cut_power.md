# Can the charge fluctuation spectrum locate a response threshold?

**The same mean squared electric transfer over one sweep gives opposite responses to a weak pulse.** Observer 2967 can predict the difference from repeated binary readings, including a reversal three sweeps later. Combining both preparations leaves more than 18.9% of the centred electric fluctuation weight above π/3 radians per sweep, yet the signed response vanishes at every frequency.

[Terminal probabilities](cut_power.json) · [Calculation](cut_power.py) · [Independent checks](test_cut_power.py) · [Earlier impulse on this guide](dwell_kick.md)

## 2a · Two signs from the same source

Use the [Level 4 path and compensated writes](price_distance.md) on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Each trial uniformly chooses one of 132 sharp placements of a lower and colour 1. Keep every launch. Let F be the unmodified A then B sweep, two continuing records including waits. The test supplies a coherent comparison of one sweep with a bypass, including its phase reference. The two sign ports have maps (I±zF)/2 with |z|=1. Both outputs are stationary because the pooled input is uniform and the maps commute with F. This timing comparison, the new aligned origin at its output, the probes and readout are supplied for simulated follow-ups.

Use the electric reading E at 2967 toward 2964, in thirds. Its possible values 0,3,4 correspond to lower, vacancy, colour. On fresh copies ask each binary question Pⱼ, “is E=j?” Combine the three answers with weights **12, −3, 4**, respectively.

1. Record whether the answers at release and after n sweeps differ. Preserve the entire no subspace. Call the weighted mismatch Dₙ.
2. In separate trials apply phase +i or −i on yes at release, with no initial readout. Take half the difference in terminal yes rates and weight as above. Call this Rₙ.

The receipt gives joint probabilities with each sign, before dividing by that sign's occurrence rate. For normalized input ρ and Eₙ=F⁻ⁿ E Fⁿ the readings are

    Dₙ = ⟨(Eₙ−E)²⟩,       Rₙ = i⟨[Eₙ,E]⟩.

For one projector the mismatch operator is the square of its difference, and the two phase taps extract the sine coefficient. The three weighted projector identities follow since for distinct outcomes i,j their weights add to (i−j)². Expand both quadratic expressions using ΣPⱼ=I. Thus Rₙ is exactly the derivative of the terminal mean under exp(iφE) at φ=0.

## Prediction without the pulse measurements

Use only the sign probabilities and mismatches at z=1,i. Write τ for normalized trace, Qₙ=(Eₙ−E)², t=τF, cₙ=τ(FQₙ), dₙ=τQₙ. Subtract the minus port from the plus port. The sign difference is Re(zt), the joint mismatch difference is Re(zcₙ), and their mismatch sum gives dₙ. The two settings therefore recover all coefficients.

For the held setting choose z=−i conjugate(c₁−d₁t)/|c₁−d₁t|. It equalizes the two conditional D₁ readings. Put Bₙ=τ(F Eₙ E) and Lₙ=τ(F E²)−Bₙ. Cyclicity gives τ(F E Eₙ)=Bₙ₊₁, so

    L₁=0,      Lₙ₊₁=cₙ−Lₙ,      joint Rₙ at ± = ± Re[i z(cₙ−2Lₙ)]/2.

The held phase is .32496809 radian and the plus probability .41952874. Both conditional D₁ values are .87811728. Dividing the prediction by the sign probabilities gives the following pulse responses, verified within 10⁻⁹.

| Sweeps | Plus | Minus |
| --- | ---: | ---: |
| 1 | .211117 | −.152582 |
| 2 | .037276 | −.026941 |
| 3 | −.008465 | .006118 |
| 4 | −.003165 | .002288 |

The recurrence holds for any unitary F. It tests the preparation and detector. A common bypass phase rotates the two calibration coefficients and cancels after adjusting z. With absolute joint rate error ε, cₙ costs at most 38√2 ε. Through n=4 the predicted joint response at the **applied** z costs at most 7·38√2 ε/2 and the pulse test 19ε. At ε=10⁻⁷ their sum is below .000021, against the smallest measured magnitude above .0013. This assumes calibrated phases, with no achieved sampling precision claimed.

## What disappears on pooling?

Ignoring the sign yields I/132. Any unitary pulse history within this sector preserves it. Thus no pulse changes a subsequent unconditioned electric reading. The same holds for each sign on decohering the bypass.

Nevertheless d₁,…,d₄ are .878117, 1.479172, 1.452150, 1.484281. For the centred electric autocorrelation the nonnegative spectral weights are the squared matrix elements of E−τE in the sweep basis divided by 132 Var(E). Their cosine moments are 1−dₙ/[2 Var(E)], with Var(E)=29/36 by the sharp launch counts. For x=cos ω on the principal sweep branch,

    (1/2−x)(1−x)[(1+x)²+1/3] ≤ 1{|ω|>π/3}.

For x≥1/2 the left side is nonpositive. Its difference from one, taken as one minus the polynomial, is (1+x)(2+4x+3x²−6x³)/6, nonnegative on [−1,1]. The cosine coefficients through four are (11,−15,−2,3,3)/24. Their mean gives the lower bound .18933. This bounds fluctuations on the finite guide. It supplies no signed susceptibility or opening of a continuum channel.

## Two frequency comparisons without fitting lines

**Even the signed response on a single port requires distinct frequencies.** Use the same stops. Frequencies below are principal absolute phase differences in radians per sweep. They are folded into [0,π]. The proofs use modes of F, but the bounds need only the joint rates.

**Moving charge.** Weight each transition i,j by 4 sin²(ω/2)|Eᵢⱼ|²/(132 d₁) in a sweep eigenbasis, ω=arg(λⱼ/λᵢ) for eigenvalues λ. This is the pooled power of E₁−E, normalized to one. Static contributions vanish. With d₀=0 the cosine moments through n=3 are

    cₙ = (dₙ₋₁+dₙ₊₁−2dₙ)/(2d₁).

For x=cos ω the first three powers average to c₁, (1+c₂)/2 and (3c₁+c₃)/4. Each test polynomial below is nonpositive outside its selected range. Its average divided by its maximum therefore bounds the fraction inside from below.

| Polynomial | Range | Maximum | Coefficients of d₁,…,d₄ for d₁ times its average |
|---|---|---:|---|
| (x+2/3)²(x−.4) | x>.4 | 5/3 | −5/36, −1/90, −1/60, 1/8 |
| (x−.45)²(−x−.6) | x<−.6 | .841 | .516, −.48125, .325, −.125 |

Each d costs at most 38ε from the two signs. Subtract this times the absolute coefficient sum from each numerator and use d₁+38ε in the denominator. For the first test also remove all |ω|≤.05 by subtracting .05² Var(E) after dividing the numerator by the maximum, since 4 sin²(ω/2)≤ω² and these off-diagonal weights use only the centred field. At ε=10⁻⁷ more than **1.33%** lies between .05 and arccos(.4), and more than **3.74%** above arccos(−.6).

**Response to the pulse.** Let Rₙ here denote the joint plus-port measurement at the held setting. Its stationary weights are pᵢ=[1+Re(zλᵢ)]/264. Then

    Rₙ = Σᵢⱼ (pⱼ−pᵢ) sin(nω) |Eᵢⱼ|².

Form a signed measure on x with these summands at n=1, combining equal x. Its total variation is at most U=√(d₁d₂)/4. Indeed |pⱼ−pᵢ|≤|sin(ω/2)|/132, so Cauchy–Schwarz gives the bound using the two squared-sine powers. Its first three moments starting at degree zero are A=R₁, B=R₂/2 and C=(R₃+R₁)/4. If all its support lies within radius r of t, then

    C−B²/A−Ar²/2 ≤ ∫ [(x−t)²−r²/2] ≤ Ur²/2.

The first inequality completes the square with A>0. The second uses the maximum absolute integrand on that support. Allow 19ε per joint R, using the lower A and C and upper |B| for the spread C−B²/A. At the same ε the spread exceeds .02056 and U is below .28493. Thus the support diameter is at least 2√[2(C−B²/A)/(U+A)], **over .663 in x**. Since cosine has slope of magnitude at most one, two response frequencies differ by over .663 radians per sweep. No positivity of the signed measure is assumed.

These two tests neither locate a gap free of other lines nor assign spatial momentum. In particular the fluctuation bands need not coincide with the separated response lines. The [independent cell phase](dwell_kick.md) uses different launches.

## 1 · When is even the fluctuation absent?

On any [registered tree](../../SPEC.md#the-local-comparison) using each edge once per sweep, the other contacts commute with that edge's flux. In the two-word block with jump j and exchange probability p, [F,E]†[F,E] is therefore the diagonal price j²p pulled back to just before that contact. For j≠0, p>0. A zero sine would require an integer multiple of π to have square (π/4)² plus a rational square, impossible by irrationality of π².

Partition the charge words by the first layer containing unequal adjacent charges. Every earlier exchange preserves each such later class, since it acts there only on equal charges. At its first mismatch a class contributes at least its probability times the sector minimum of nonzero j²p. Thus summing D₁ over all edges gives at least that minimum for **every** preparation in a mixed-charge sector. The minimum exceeds .499 on this guide. On a connected uniform-charge sector every internal flux is constant. A neutral upper among vacancies still moves with probability 1/2 on the first edge in the control, while all electric transfers vanish.

The argument covers charge and flux readings with the fixed exterior. It excludes a polarization signal from empty or uniform-charge words through these operations. A material with charge fluctuations needs a separate signed response test. The comparison fixes neither a lightest charged rest energy nor a change of intrinsic coupling at independent physical momenta.
