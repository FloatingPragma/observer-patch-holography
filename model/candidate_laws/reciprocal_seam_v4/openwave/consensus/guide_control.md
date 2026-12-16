# From a local phase to a field measurement

**On the prepared neutral guides, any fixed finite list of the two-sign field questions can be implemented to arbitrary accuracy by the v4 turn, sharp presence and classical feedback.** This removes the need to posit a continuously tunable interaction for those questions. It leaves a substantial apparatus requirement. The construction uses extra seats, heralded preparation, reversible controlled appointments, storage and time.

[Short physical sequence](turn_phase.md) · [Phase synthesis](turn_powers.py) · [Propagation and flag calculation](guide_control.py) · [Numerical record](guide_control.json) · [Tests](test_guide_control.py)

## 2a · Which question?

Use the [paired guide](paired_moment.md) and its blank Ω. Before seeing any replies choose real profiles u, origins, directions and weights. On each pair let J(n) be the two-pilot operator at n sweeps. The desired question uses

    B = Σₙ uₙ J(n),     U = exp(iB),     Kᵣ = (I+r exp(iβ) U)/2.

After a reply r=±1, keep the unnormalized vector Kᵣψ and select the next setting. Independent pairs can contribute to the same B, with the prescribed weights absorbed into u. This includes the [adaptive test](field_sequence.md). The comparator needs the prescribed profiles and the actual turns. No two-point table or desired reply probability enters its instructions.

**What a letter costs.** Use the two-seat difference for every reference, tap and flag letter. The same path sweep on both copies intertwines this encoding with the old one-mark sweep exactly. A sharp mark and a pair of empty answers prepare each initial reference with probability 1/2 as in the [short test](turn_phase.md). Prepare all blank registers and flags before starting, on disjoint seats. For b blanks, allowing L independent attempts per blank, a preparation failure occurs with probability at most b·2⁻ᴸ. Retain this outcome and count the appointments. Comparisons conditioned on a ready instrument must use that same readiness convention.

### 1 · A phase between any two letters

Let H be the four-site word of [TurnPhase.lean](TurnPhase.lean), where the Lean file calls it M. On the two-dimensional incident-sum kernel it has the form

    H = cos α I + i sin α N,     cos α = 1/16384,     N² = I.

Here N is traceless Hermitian. Powers of H are dense in the rotations exp(itN). If α/π were rational, twice its cosine would be a rational algebraic integer and hence an integer. The trace 1/8192 excludes this. A circle rotation by an irrational fraction of a full turn has arbitrarily small nonzero steps by the pigeonhole principle, and multiples of these steps approximate every angle.

Use w from the short test as first unit vector. The other basis vector of the Lean computation has overlap 1/2 with w. From the first column of M,

    z = ⟨w,Nw⟩ = 13143/√(16384²−1) > 1/2.

Swapping the first two seats gives opposite signs on w and its orthogonal complement in this plane. Conjugating N by this swap gives N′. In orthonormal coordinates with Z=diag(1,−1),

    N + N′ = 2z Z,     NN′ + N′N = 2d I,     d=2z²−1.

A symmetric product exp(iaN) exp(ibN′) exp(iaN) equals exp(iφZ). To see this, set sin b = sin φ/(2z) and take cos b positive. Choose 2a to rotate the vector (cos b, d sin b) to (cos φ,(1+d) sin b). Their lengths agree. Expanding the three factors gives scalar cos φ and imaginary part sin b (N+N′). In particular, on the occupied product w this gives the chosen phase. Every word in this prescription acts exactly as identity when at most one of the letters is occupied. Errors are bounded in vector norm, including leakage into the unused part of the kernel.

This implements exp(iφ P Q) for the occupation projectors P,Q of any two letters on separate registers. For a one-letter phase put the other mark in a fixed reference letter. Only a fresh neutral reference is needed. The general idea of encoding operations through exchange is related to [DiVincenzo and colleagues](https://arxiv.org/abs/quant-ph/0005116). The word and approximation here use the single angle of [registered v4](../../SPEC.md#the-local-comparison).

### 2 · One flag can control the entire sum

Let F=(I−Z)/2 select the flag's second letter. Conjugating exp(iπ PF) by a Hadamard on the flag gives X controlled by P, denoted V. Put D=exp(iθ Q Z/4), a product of two two-letter phases. Since V reverses Z exactly on P,

    exp(iθ P Q/2) V D V D† = exp(iθ P Q F).

This uses seven two-letter phases. On each guide undo the pilot split, compensate its known phase and apply a Hadamard between the reference and the selected tap. The operator X of the pilot now has diagonal entries +1,−1 and zero on every other letter. The two-guide product therefore uses four instances of the displayed formula, with signed θ. Undo the basis change. Including the two pilot phase corrections and their inverses costs at most 32 two-letter phases. Other coherent steps are exact turn words.

Run n free sweeps before this operation and reverse them afterwards. Each inverse turn is three ordinary turns. This conjugation gives the controlled exp(iθ J(n)). No holder needs to erase a written observation. Reverse only unobserved motion. The matched records used to implement a reversal keep accumulating. The index n labels the interrogation of a prepared mode. The apparatus records additional preparation and control time.

For r rounds, run each appointment in order with angle uₙ/(2r), then in reverse order with the same angle. Repeat this round r times. Its limit is controlled exp(iB). For example with L=Σ|uₙ|, one round and the target exponential agree through second order by symmetry and the first derivative. Bounding all higher coefficients by Lᵏ/k! in both series gives total error at most exp(L/r)L³/(3r²) after telescoping. For several independent pairs, apply their controlled operations to the same flag since the terms commute across pairs. Split the flag, set its relative phase β, recombine and read its two letters sharply. Each physical seat within one letter gives the same conditional memory up to normalization and phase. This realizes the stated Kᵣ with its actual disturbance. A fresh flag can ask the next question without replacing either guide.

The construction requires the chosen order of visits throughout. A bound δ on the vector error of a gate on the ideal encoded inputs also bounds each term in the telescoping comparison with the actual word, whose later factors preserve norm. Keeping the outcome flags orthogonal gives the same bound on total variation after reading them. For feedback one may pad the possible histories and use the maximum branch error at each stage. Thus for each finite detector panel the control errors can be made smaller than any prescribed tolerance. Combining this with the [fixed-history limit](field_histories.md) gives a family of such detectors with the free-scalar record law, subject to the stated independent copies, angular sampling, clock calibration and refinement. This argument covers the binary kick instruments. A spectral bin with a specified conditional update needs an additional construction.

## How long is finite?

For the two profiles at N=8, one pair and 15 appointments, the [calculation](guide_control.py) launches the two reversed pilots explicitly. An orthonormal change of numerical coordinates keeps their entire span. It calculates the ordered pulses, then the four joint probabilities on the continued branches. The comparison using the earlier sharp-return measurements agrees with the exact finite target within 2×10⁻¹⁴. Conjugating the free propagators alone preserves every launch position probability and changes the four-outcome law by **.28996** in total variation.

| Symmetric rounds per question | Difference from the intended one-pair law at ideal phase precision |
|---:|---:|
| 1 | .0939512 |
| 8 | .0019189 |
| 32 | .0001204 |
| 128 | .00000753 |

For a finite turn budget, put p=940703404151 and q=3762959830876. The [rational check](turn_powers.py) bounds π by the alternating series for 16 atan(1/5)−4 atan(1/239) and α by π/2−arcsin(1/16384). The latter tail is at most x¹¹/(1−x²) after degree nine, with x=1/16384. The integers are coprime, so choose the exponent below q whose residue times p gives the nearest of q equal angular divisions. The rotation error is at most

    π/q + |qα−2πp| < 1.04 × 10⁻¹².

Thus at most 245,760 two-letter phases on one two-question history cost less than 7.67×10⁻⁷ additional error. At 128 rounds the resulting estimate is **below .0000083** relative to the intended finite program, conditional on readiness. This combines a numerical product error with an analytic turn error bound. The large bound allows up to **6.33×10²⁰ adjacent turns inside the phase blocks alone**, before routing. It is a sufficient construction, with no claim of an optimum or of replaying that many visits. The short [3,419-turn flag program](turn_phase.md) is the direct discrete replay.

## A control for a proposed geometry measurement

On the same N=8 profiles, compare the blank with an unreported equal choice of W(g) and its adjoint. The sign is common across copies. Read the positive real-interference flag of the four-kick product W(f)W(g)W(f)†W(g)†. On other launches ask only W(f). With exact phases, the calculated absolute changes of hit rate are

| Independent pairs | Closed product | One kick |
|---:|---:|---:|
| 1 | .0041563 | .0282423 |
| 4 | .0150612 | .0630506 |
| 64 | .0020801 | .0801707 |
| 1,024 | .0001355 | .0810423 |

The disappearance of the first signal has an exact explanation. At fixed covariance C and increasing independent copies, the Weyl relations make the closed product exp(−2i Im C(f,g)) times identity. The single-kick change tends to exp(−C(f,f)/2) times (1−cos(2 Im C(f,g)))/2. Thus the source remains detectable even as this phase comparison loses it.

More generally a product of Weyl kicks whose profiles sum to zero is a scalar in the limiting field. If every interfering alternative of a detector has the same total displacement, the field part factors out on that outcome. With source-independent controls and initially independent flags, the reply probabilities cannot reveal the preparation. The argument iterates for feedback if this factorization holds for every outcome and history, including any coherent memory alternatives. The source was prepared **before** the whole test. Inserting W(±g) between the two probe kicks changes the question. W(f)W(±g)W(−f) and W(±g) carry a measurable relative phase. A flag preloaded from the source, unequal endpoints or a change of propagation law also falls outside the argument. A finite-copy phase contrast by itself cannot calibrate a surviving change in range.

## 2a → 2b · What transfers

[The free scalar action](../row_28/current_field.md) uses a particular angular measure, a directional delay rule and a normalization. The detector result supplies access to ordered questions on the paired version under controlled appointments. A physical correspondence requires an independently identified population with these propagation and timing comparisons, common angular and spatial calibration, and the same preparations. Nothing here identifies the guided delay with an observer's proper time, converts this scalar into the observed interacting fields, supplies gravitational backreaction or assigns an isolated rest mass. Increasing the formal resolution does not extend an archived Level 202 journal.
