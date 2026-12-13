# Can the same reading be recovered from phase and charge?

**For a single moving marker, a relative phase comparison restores a conserved reading on six charged guides.** It reduces exactly to the neutral sign experiment at zero detuning. The simplest sum of two such readings fails a connected two-marker test. These comparisons do not set an absolute energy zero.

[Calculation](response.py) · [Results](response.json) · [Checks](test_response.py) · [Electric counterexamples](DETUNE.md) · [Matter action](../../research/observer_clock/ACTION.md)

## A reduction forced on the neutral path

Let U denote the period on the one-upper sector after stripping a common phase. Here the uniform upper has multiplier 1. On the alternating path put X_A = Σₐ Xₐ and similarly for B. The individual Xⱼ are dyads on the difference between adjacent unit vectors. Non-neighbour products vanish. Adjacent differences have inner product −1, so Xₐ X_b Xₐ = Xₐ. Write β = (1+i)/2. Expanding [the open-path signs](INVARIANT.md) gives

    Q_A = 2(X_A+X_B) − β X_B X_A − β* X_A X_B
        = 2I − (1−i)U − (1+i)U†,    U = (I−β X_B)(I−β X_A).

The subtracted dₐ/2 terms cancel |β|² Xₐ from each adjacent conjugation. The prefix identity transfers the same polynomial to the original priority order. Thus a relative multiplier exp(−iE) gives

    f(E) = 2(1−cos E+sin E).

This predicts a second instrument from the [one-upper beat experiment](../consensus/RECOIL.md). On its branch 0 ≤ E ≤ π this is positive away from zero, with f(E) = 2E + O(E²) near zero. It folds at 3π/4. Inverting a sign measurement alone can give two different frequencies. The one-marker identity is special. Products on disjoint bonds need no longer vanish with several markers.

## Six charged comparisons

Take holders 2, 5, 21, the matching 2–5 then 5–21, two identical colours and one lower. Use [the cut records and external holds](SCREEN.md) with added profile u. Keep the phase of the entire sweep relative to one of its own modes. Order the three angles −arg λ around their circle and take the first mode after the unique gap larger than π. Call its multiplier λ₀. This choice depends only on phase differences. The gaps exist for these six guides. For example at zero applied profile the angular spread is 2.293531 and a unit shift on both links changes the one-visit scalar potential by at most 10/108. Along the shift the change of any unwrapped sweep angle is bounded by the integral of the two visit generator norms for the change, at most 20/108. Thus the perturbed spread stays below π. The ordering can be checked separately using the [two-mode interference settings](SCREEN.md#which-unperturbed-charge-line-participates).

Use V = U/λ₀ and apply the same polynomial Q(u) = 2I−(1−i)V−(1+i)V†. This is an extension of the meter chosen for this test. It is positive on this arc and commutes with its sweep by construction. At u = 0 the common field price drops out and the matrix equals the neutral one. The field coefficients, signs and contact order come from the source. The choice to continue the polynomial to charged inputs is a hypothesis. The coincidence of these properties does not uniquely select the extension.

**Readout.** On separate copies measure the three terminal lower probabilities pᵢ and two relative signs for each pair i,j. Give the second alternative a phase 1 or i, then measure the odd port with its electric write. For non-neighbours conjugate an adjacent sign by a full exchange to bring the pair together, undoing the route. The tree cut records are unique for each lower position. The sign and the phase standard are supplied. With launch amplitudes z at that stop the probabilities are o(w) = |zᵢ−w zⱼ|²/2. Recover the real and imaginary parts of zᵢ* zⱼ as (pᵢ+pⱼ)/2−o(1) and o(i)−(pᵢ+pⱼ)/2. Weight the diagonal by Qᵢᵢ and each reconstructed pair by 2 Re(Qᵢⱼ zᵢ* zⱼ). This takes one terminal measurement per copy. Compare the same bank after 0, 1, 2, 8, 32 and 128 complete sweeps, with two continuing counts per holder per sweep.

For the [two indistinguishable position histories](DETUNE.md) with u = (0,1), the resulting Q readings are **2.021387 and 2.114821**, unchanged within 10⁻¹¹. The unshifted meter reads 2 on both at launch and 1.975734 and 2.095285 one sweep later. The phase-sensitive terms distinguish the two preparations even at release. On these arcs ‖Q‖ ≤ 2+2√2. An absolute probability error ε and exact matrix calibration give an error at most (3+12√2)(2+2√2)ε per mean by the triangle inequality. At ε = .0001 this bound resolves the separation. A matrix uncertainty η in operator norm would add η.

## What does this imply for the Lagrangian?

In the [source action](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service) the interpolation for a matching is i∂τψ = Hψ. Start a cycle with G = Q(u), or the full neutral many-upper invariant on its own domain. Within each visit carry G by exp(−iτH) G exp(iτH), passing its endpoint into the next visit. This gives i∂τG = [H,G]. Conservation over a sweep makes G periodic. The transformation ψ ↦ exp(−isG(τ))ψ commutes with i∂τ−H for constant s. In the symmetrized action a varying s adds (∂τs)⟨G⟩ to the Lagrangian to first order. Stationarity for endpoint-zero variations gives a conserved mean. The comparison thus has a symmetry of the given release action, even across a switch. This procedure works for any operator commuting with the sweep. It does not imply invariance under a change in the timing of the contacts or identify the charge as physical energy. There is no new clock, gauge current, repair balance or term in the law.

## Two tests of additivity

1. On two independent copies of u = (0,1) use the two respective nonzero lines, .877532 and 2.277270. The separate readings sum to **7.079849**. Applying f to the combined phase with the product reference gives **3.973408**. Even for two isolated neutral links at π/2 the sum is 8 and the joint polynomial gives 4. The tensor sum on independent guides remains conserved.
2. On the same three holders replace another colour by a lower. Order the alternatives xy, xz, yz by the sites occupied by lowers. Keep the exterior readings (−1,0,−4), with x,y,z corresponding to 2,5,21. The interior cuts are (−2,−5), (−2,−1), (2,−1). A connected exterior can balance the −5 total with five colours. Try a particular lift L of the one-marker matrix from u = (0,1). Sum the two diagonal entries and use Qᵢⱼ for a move j→i if i is free. Treat the two lowers symmetrically. This is an explicit extrapolation to a different held charge. It gives a testable hypothesis about the response. The sharp xy mean **increases by .279819** in one sweep. With W the new sweep, W[yz,xy] = 0 because the first contact is already full. The computed [L,W][yz,xy] is −.051608 + .630347i. Any diagonal correction contributes exactly zero to this matrix element of the commutator. Thus this lift cannot be made conserved by any diagonal price, even one depending on both cuts. The interference part must change for a conserved lift in this class.

**A simpler reading works for exactly this three-site case.** Follow the complementary colour. In order of its address x, y, z the fields are (2,−1), (−2,−1), (−2,−5). These equal minus the one-marker table with u = (0,3). Squaring removes the minus sign and every exchange just moves the complementary address. Reversing the basis order therefore carries both registered generators to the one-marker calculation without a fitted coefficient. The predicted lines are .968424 and 2.280133. On the sharp xy launch the corresponding terminal meter reads **2.710137** at each of the six stops. This accounts for the interference missed by adding the two individual prices. It uses the actual new exterior. Two lowers on four sites would already have two complementary colours, beyond the one-marker argument.

The second exclusion uses floating point matrix elements far from zero. It applies to this preparation, this lift and these holds. A different local interaction observable could work. The [reference ambiguity](STORE.md) would still require a separate physical calibration.

[Replay and source hashes](README.md#replay)
