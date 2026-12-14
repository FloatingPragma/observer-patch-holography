# How soon can one observer detect the central change?

**290 needs one continuing record, 291 needs three and 288 needs five.** These are sharp limits for local access to a stationary correlation on this guide. Observer 288 alone can also measure the three contact changes. Two-way signals constrain how the shared history can be timed. A clock calibrated entirely by short local comparisons would miss the predicted exterior redshift.

[Trial](echo_depth.py) · [Probabilities](echo_depth.json) · [Independent checks](test_echo_depth.py) · [Finite clock and inverse proof](EchoDepth.lean) · [Optical comparison](sky_shape.md)

## 2a · A local test with no remote sender

Use the [six-holder trial](../row_26/six_radii.md) on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Use positions 0 to 5 for 288–291–290–481–483–480. Layer A serves 12 and 34, layer B serves 01, 23 and 45. Everyone counts their own continuing records including waits. Start a test immediately before the first inward contact of that observer. This is age one for 288 and 290, age zero for 291. Keep all other contacts live.

Take the uniform reference on six three-colour stocks. Add t times the inner preparation less its dephased comparison, as in the [fourth-sender control](../row_26/fourth_signal.md). Write |j⟩ for colour 2 at j and colour 1 elsewhere. The change is −t/6 on each of the six off-diagonal entries joining j to 5−j and zero elsewhere. Both signs are possible for |t| ≤ 2/243. Use t = 1/128 in the trial. This comparison is stationary under each layer. It changes the [conserved longitudinal score](../row_26/action_probe.md) by t/3 and leaves the mean longitudinal pressure unchanged. No physical mass unit is assumed.

Use the transported [native port](port_pulse.md) as colour 2, its conjugate as colour 1. On separate copies let the observer apply the signed phase ±π/6 or do nothing on colour 2, then test that colour locally. On the three-count experiment at 291 apply a second, fixed +π/6 after one count in **every** arm. Single-site address, orientation, terminal detectors and the intervening pulse at 291 are supplied. There is no selection of returns.

| Observer | Counts | Plus hit less minus hit, per t | At t = 1/128 |
|---|---:|---:|---:|
| 290 | 1 | −1/6 | −.001302083 |
| 291 | 3 | (√3−2)/48 | −.000043612 |
| 288 | 5 | 1/48 | .000162760 |

The sign of each survives absolute error .000020 per raw hit probability. Without the second pulse 291 has zero contrast at three and −t/48 at four. Reversing the preparation reverses all signs. Turning off the released exchange while keeping the schedule and charges gives zero. The previous four-colour control gives exactly zero at every stop for this analyser when diagonal in this basis. It is invariant under every swap and every applied phase. Use this last fact only for the specified alignment.

### Why no shorter local test works

Let d be the link distance to the nearest holder of the opposite half. The undisturbed comparison has zero reduction on either half because every added coherence differs on both halves. Consider **any** history of local instruments at one site, with a private independent memory and with adaptive decisions restricted to its own outcomes. Fix a complete branch. Write the product of the branch operators in the interaction picture at an intermediate stop. Move earlier operators forward and later ones back by the unprobed visits. This is just inserting inverse unitaries, leaving the unprobed preparation at the chosen stop and the same branch probability. Its stationarity is essential.

For a span of at most 2d−2 choose a stop within d−1 steps of both ends. Each conjugated operator expands by at most one neighbour per step. The branch effect therefore acts on the same half and private memory. Every such probability agrees exactly, including missed outcomes. This proves the lower bound for fixed visits, no communication from another site and no memory correlated with the launch. The table attains it. The values 1, 3 and 5 are lengths of histories needed to distinguish two preparations. They do not time the flight of a particle from the centre.

### A local measurement of the action derivative

Let Tₙ be the plus hit less the minus hit at 288. Let Fₙ be the sum of those two hits less twice the idle hit, divided by 2(cos(π/6)−1). Use the same uniform reference and a perturbation in the three marker directions of the [source comparison](../row_26/six_radii.md). For changes o, m, i of the outer, middle and central odd probabilities the hit frequencies give

    T₁ = −o,     F₃ = −o/2 + m/4,     T₅ = −o/8 − m/2 + i/8.
    ΔQ = 10o + 4m + 2i = 16T₅ + 48F₃ − 36T₁.
    T₇ = 3T₅/4    (held out).

To check this, let D be the marker perturbation and U the unpulsed sequence of exchanges. In the addressed row j the change from no pulse is the real part of

    (exp(iθ)−1) 2 Uⱼⱼ Σₖ≠ⱼ Dⱼₖ conjugate(Uⱼₖ).

At 291 include the second pulse in U. At 288 the rows of nearest-neighbour swaps give the three displayed coefficients. [The tests](test_echo_depth.py) propagate the full transported port on all 729 words, including the alternating contacts away from the receiver. With error ε per hit, the errors of T and F are at most 2ε and 2ε/(1−cos(π/6)). Thus ΔQ has error below 821ε, resolving its sign here at ε = .000001. This is a separate apparatus from the neighbouring sign measurements. An arbitrary extra correlation can affect the inverse. Even an invisible diagonal component can change the actual sign probabilities.

### Why 1, 3 and 5 generalize

On an open alternating path of 2m holders with one marker, assume stationarity under **each** layer and fixed normalization. In cyclic order 0,1,3,…,2m−1,2m−2,…,2 the permutations of A and B are x ↦ −x and x ↦ 1−x. On the marker space each layer is aI+bS for its permutation S, with a=(1−i)/2 and b=(1+i)/2. Commutation with both layers therefore implies translation and reflection invariance in that order. Hermiticity makes the matrix entries real. Its independent off-diagonals are cⱼ for cyclic separations j=1,…,m. The uniform reference plus a traceless change on this block gives the same differential test.

**At 2j−1 counts one endpoint can recover cⱼ, after subtracting earlier terms. No shorter local history suffices in general.** The lower bound uses the midpoint argument. At 2j−2 the endpoint sees only the first j physical sites at the midpoint. They occupy j consecutive cyclic places, of diameter j−1. Perturbing a uniform marker by a sufficiently small real symmetric shift at distance j alone leaves that marginal unchanged. Adding and subtracting ε times the two opposite shifts, counting a coincident shift once, is positive for 0<ε<1/(4m).

For the upper bound start on B and write U=B(AB)^(j−1). From the endpoint, site 2j−1 is reached just once, with amplitude b^(2j−1). The other site of cyclic distance j, if distinct, is still out of reach. The endpoint return is

    U₀₀ = a binom(2h,h)/4ʰ,     h=floor(j/2).

To derive it set F=AB. On each Fourier pair ±q the two reflections interchange the frequencies. Multiplying the two turns gives F−F⁻¹=−i(1−cos q)I, also at q=0,π. The endpoint contributions to B and BF⁻¹=A⁻¹ are a+b cos q and 1 after pairing. Thus the generating series for B F^(j−1), starting at j=1, averages

    (a+b cos q+z) / (1−z²+iz(1−cos q)).

Through j≤m the coefficients have degree ≤j in cos q. The 2m-point average equals the circle average there. The reciprocal denominator has mean 1/[(1+iz)√(1−z²)] near zero, by expanding the geometric series and averaging even powers of cosine. The total mean is a[(1+z)/√(1−z²)−1]/z, giving the stated return. The new coefficient inside the pulse sum before the factor two is therefore (−i/2)ʲ binom(2h,h)/4ʰ. The signed quadrature detects odd j and the even quadrature detects even j. Its magnitude decays as 2⁻ʲ/√j. This is a finite identifiability theorem, with no uniform precision guarantee or assumption that an arbitrary long path occurs in the archive.

## 2b · What a causal clock must do

At the B contact of 291 and 288 let each independently draw one of three orthogonal colour tags uniformly and write it locally with probability r, retaining no write flag. Otherwise leave the stock alone. Immediately after B record a noisy colour j with effect (1−h)I/3 + h|j⟩⟨j|. Compare the receiver's outcome to the **other** tag. Do this twice in the same run, at the B contacts starting at local counts 1 and 2K+1. Keep every outcome. These are supplied instruments on the registered interaction.

In **either** direction, conditional on any earlier history, the match probability is

    1/3 + rh/3.

Without the sender's write its fresh tag is independent of the receiver. With that write the stock is a product with the rest. A half exchange mixes the two match probabilities equally, since its commutator has zero diagonal in the tag basis. Averaging the sender's tag gives (1+1/3)/2 before the noisy read. The opposite tag is independent. This proves the result for every later separation without evolving a special background for millions of counts. Turning off exchange gives 1/3. At r=h=1/64 the change is 1/12288. An error below .000040 per measured probability resolves both directions against the control.

This comparison can be made weak. The two unflagged write channels disturb the joint input by trace distance at most 2r. For the positive square-root readout, after dividing out the uniform outcome amplitude, either joint Kraus operator has spectrum in [1−h,1+2h]. Applied to a purification it changes the vector by at most 2h before normalization and 4h afterwards. Thus after either pair of readings the disturbance due to that appointment is at most 2r+4h, even conditionally. Free unitary propagation preserves this bound. The measurement cost, continuity of the assigned clock events as the instruments weaken and available detection resolution are independent issues.

### Two-way timing without identifying a flight time

Try a static description with coordinate intervals u and v per sweep at near 291 and far 288. The observers need no common origin. Give each B operation up to a whole sweep from local write to local read. Assume fresh unpredictable choices, no other signalling, and the same event windows independent of tag and outcome. With both causal influences the two intervals must overlap. Write e for the initial difference of their start times. The two appointments require

    −v ≤ e ≤ u,        −v ≤ e + K(v−u) ≤ u.
    K |v−u| ≤ u+v,     (K−1)/(K+1) ≤ v/u ≤ (K+1)/(K−1)  for K>1.

[Lean](EchoDepth.lean) proves necessity and sufficiency for these interval constraints. A known minimum transit time could strengthen them. With steady proper durations τ at each station, z=N_far/N_near=(τ_far/τ_near)u/v. Comparing two preparations bounds the change in log z less the change in log proper-duration ratio in absolute value by 2 log[(K+1)/(K−1)]. At K=2²⁰ this is below .000003815. The long horizon is a supplied comparison.

**Consequence for OW-26 and OW-27.** If the same static interpretation persists for arbitrarily large K, u=v. Take this limit at each preparation before differentiating. To transfer to the unprobed source require continuous timing in the weak-instrument limit. Under the [independent regional and radial assumptions](../row_26/six_radii.md), at fixed area radii 3L/2 and 5L/2 the required derivative of log z per t is 16κ/15, strictly positive. Thus log(τ_far/τ_near) must have **that same derivative**.

Any preparation-independent conversion from counts, or a conversion using only the undisturbed marginal of either half, gives zero. So does any rule using only isolated local histories spanning at most two counts at 291 and four at 288. Those calibrations cannot give the required static exterior under the stated conditions. A proper duration inferred from longer histories or from shared readings remains possible. A finite K alone gives no derivative bound. This test neither establishes zero gravity nor equates the supplied contact history with the geometry of all observers.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.echo_depth"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_echo_depth"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_27/EchoDepth.lean
~~~
