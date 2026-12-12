# How the thresholds and charge readings are obtained

[Results and replay](README.md) · [Whole readings](readings.json) · [Measurement order](projection.json) · [Three groups](blocks.json) · [Scalar implications](Threshold.lean)

## Equal inventory and integer turns

For target length n use the open path from 0 through n−1. Put p=0 in N and p=1 in P. The receiver is the rest of the ring. Choose clockwise signed readings in thirds. Let b be the reading on 9→0. For the charge qᵢ at each site the remaining nine readings are forced by Gauss,

    Fⱼ = b + ∑ᵢ₌₀…ⱼ qᵢ.

Closed booked exchanges from integer initial words keep b integral. During a dwell with the outside label held, exchange on the closing bond either leaves the words identical or is excluded. The two exterior readings are b and b+3p. Their price is X = [b²+(b+3p)²]/18. The neutral station independently minimizes X at zero. The positive minimum is 5/18 at b=−1 and −2. Orientation reversal sends b to −3p−b and reverses the interior path. A terminal outward sum across an interval i…j is Fⱼ−Fᵢ₋₁. [Both orientations](contrast.py) reconstruct every charge directly.

Inside, sum (I−S)/2 over consecutive pairs, where S is the [full dressed exchange](../../../electric.py), and F²/18 over internal links. Count X separately. The equal-weight, held-station comparison adds tD for 0 ≤ t ≤ 1. Here D is half the number of inner ends differing from the station. Indeed, an exchange with an unlike label leaves the measured sector, while the like exchange is the identity. This is the compression of the actual crossing generator. With the station free to change it is only an instantaneous mean on a sharp station input.

The eight-site control puts one weak and one vacancy on the two outside sites. Its receiver has a common load contrast 8, dropped in both arms. Relative to that constant its two-location operator is

    (1/2) [[1,−1],[−1,1]] + diag(b²,(b+3p)²)/18.

The [integer square-root calculation](lines.py) encloses the lower line. Filling the vacancy with another upper gives the same difference. In N the two identical uppers return even, giving precisely the lower price. In P the two arrangements are distinct, with the same prices and exchange as for a lower and vacancy. The nine-site test uses these very same stocks with that additional upper on the target side.

## A finite lower bound for the unrestricted preparation

The [open colour frame](../neutral_singlet_profile/measure.py) gives five singlets. For each possible pattern of six colours and weak positions, [lines.py](lines.py) takes an integral change of basis. It checks orthogonality, every adjacent colour exchange on all 90 sharp colour words, and the full weak-position changes. In these coordinates the operator has diagonal positive metric G. Its off-diagonal entries are nonpositive and the exchange graph is connected. Conjugating by √G gives a real symmetric matrix. Replacing amplitudes by absolute values cannot raise its minimum. A nonnegative ground vector with a zero entry would vanish on every neighbour and therefore everywhere. Two linearly independent lowest vectors would admit a nonzero combination vanishing at one site. The lowest vector is unique up to scale and can be chosen strictly positive.

For any positive trial x, the ratios (Hx)ᵢ/xᵢ enclose the ground energy. Their average with positive weights gᵢGᵢᵢxᵢ is that energy because g is the ground vector and H is self-adjoint in G. The [weighted bound](Threshold.lean) needs no estimated spectral gap. Numerics propose x. Integer products on the rounded x with 108H and outward rounding in 10⁻⁸ give the bounds in the receipt.

Represent reflection pairs by b=0…4 in N and b=−1…3 in P. Outside these ranges X alone is at least 50/18, above the recorded minima. The comparison includes every integer winding on this aperture. The measured zero-cost winding of N and least-cost return of P coincide with these lowest unrestricted lines. The two eight-site controls give the same ordering of return sectors. Parking the electric dwell gives a neutral and positive difference below the integer enclosure resolution.

For the nine-site comparison, write E(t)=min(A+X+tD) over states and integer turns, with A the measured internal contact and electric cost. All neutral internal costs are at least 1.60297366. Beyond the explicit neutral turns the minimum internal sum of squares is 35 at b=5 and 64 at b=6. All prefixes at 6 are nonnegative and increase thereafter. Reflection handles the other end.

For P, let D₁ be the crossing reading on a minimizer at 1. Testing it at 55/54 gives

    D₁ ≥ 54[E(55/54)−E(1)] ≥ 0.99639180.

Testing the two minimizers against each other gives Dₜ ≥ D₁ for t<1. Hence

    Aₜ+Xₜ = E(t)−tDₜ ≤ E(1)−D₁ ≤ 2.52224051−0.99639180.

Use Xₜ ≥ 5/18. The internal difference is at least 0.35490272, including t=1 by taking the measured minimizer itself there. The extra exposure was chosen for an integer diagonal. This statement concerns the internal meter on the unrestricted singlet. It is separate from the repeated alternating preparation.

## When the positions are read

The [earlier alternating detector](../../row_12/three_regions/README.md) distinguishes a complete triple comparison from a projection on the two colours. On the chosen tree, transpositions of adjacent sites permute the labels and write exactly the corresponding prefix change. All paths ending with the same labels and b agree on every seam. Do not copy the intermediate labels or currents.

1. **Weak positions opened first, then only colour parity.** Require one weak per consecutive triple. Apply the three odd pair tests to the remaining colour ranks. On the unrestricted stopped N this joint event has probability 0.00202494. Its conditional second moment is −4.42225 squared steps times e. The very last shell is positive. [Direct calculation](meter.py)
2. **Terminal alternating test.** Reveal one weak per triple without its address. On each triple add all six permutations with their signs divided by six, using the actual adjacent exchanges. Recombine before revealing any address. [The replay](alternating.py) checks these paths against an independent colour calculation. For stopped N the probability is 1.25713 × 10⁻⁸. Its shell means are +.22015, +.44030, −.22015, −.22015, −.22015. Revealing weak addresses before this same test changes the probability to 7.49978 × 10⁻⁵ and the centre to +.18928. Group total charge commutes with the alternating tests. Individual positions do not. The original low-line probability on remeasurement after the coherent success is again 1.25713 × 10⁻⁸. Assigning the unperturbed energy to this disturbed output would be unjustified.
3. **Continually checked triples.** The colour pair at fixed weak position is antisymmetric. The singlet of the three antisymmetric pairs has 48 signed words. Alternation fixes all 27 placement amplitudes by permutation sign. The surviving space on this colour singlet has three orthogonal columns, one for each group holding the minority weak value. Each has squared integer norm 48 × 27 = 1296. Write V for those columns divided by 36. The [source](../../row_13/uniform_source/README.md) in this basis is (1,z,z²)/√3 for either primitive cube root of unity z. Its location distribution is uniform. Use a separate energy filter to select the lowest line of V†HV. On any fixed sector of this finite experiment the Taylor expansion V†exp(−iHτ/m)V = I−iV†HVτ/m+O(m⁻²) proves convergence after m successful checks. The [record](blocks.json) also keeps the failure probabilities for 8, 64 and 512 repeats. In the held case this test takes the exterior label comparison in its continuous limit first.

In the stopped experiment 54V†HV on N has diagonal (456,432,456) and consecutive couplings −3. For P they are (453,429,507) and −3. The electric and contact costs and return charges, rather than an input minority preference, set those frequencies. The middle group has more positive charge when it receives the upper more often. Alternation distributes that charge equally across its three members. At the measured return, retaining the crossing contacts preserves the centre's sign. The [complete circulation comparison](projection.json) also considers b from −14 through 14. Outside, the two crossings alone exceed all displayed minima. For the held case the lowest neutral line across this larger family has b=±1 and the opposite sign.

## Independent fragments

Use the [nine-person inequality](../../row_13/uniform_source/Nine.lean). There are 81 assignments of weak positions and minority group. From each there are six local weak-colour swaps and two exchanges of the minority with the other weak stocks. On fresh copies compare idle with each exchange, with relative phases 0 and π/2. Resolve the final word after interference. For each directed assignment pair i,j sum the lengths of the two probability differences over the colour words. This gives rᵢⱼ. The [calculation](contrast.py) verifies that summing the signed differences first gives the same answer here.

For a component with assignment probabilities pᵢ the Cauchy bound is rᵢⱼ ≤ √(pᵢpⱼ). If openings factor across a nontrivial split, each part must have fixed counts of weak stocks in every triple and fixed total minority count. Any eligible exchange across that split is absent. The eight edges on the nine holders form a tree at every assignment, so at most seven neighbours remain. For any fixed positive weights wᵢ,

    2 wᵢ wⱼ rᵢⱼ ≤ wᵢ² pᵢ + wⱼ² pⱼ.

Summing in both directions gives a ceiling of 7 on Σ wᵢwⱼ rᵢⱼ / Σ wᵢ² pᵢ. The triangle inequality in the numerator and linearity of the denominator preserve the ceiling under mixtures, including different splits.

With unit weights the original comparison gives 6.500 and 6.326 and cannot reject that ceiling. A follow-up uses the inverse square roots of the 81 assignment probabilities on calibration copies. Hold these weights fixed for the exchange test and all mixture components. The weakest assignment has probability above 0.000053 in the four displayed cases. All 648 directed comparisons saturate Cauchy, giving 8. Retain a record of the minority group to obtain 6. Retain just the first holder's type to obtain 6.2222. This last dephasing is a mixture with fixed first type in each component. This readout distinguishes joint coherence on the specified stocks. It supplies no absolute binding energy or free-motion test.

## Reversible pickup

[The pulse](pulses.py) transposes sites 0 and 9 by the open path, restores them through the closing contact and then transposes 5 and 9 on the open path. It reaches the selected P sector precisely on words with a colour at 0 and a lower at 5. The first closed excursion changes b by −1. All other circulation results remain in the rejected outcomes. Weak transfer alone from either end writes 0 or −3 and misses the least-priced P winding. The inverse pulse undoes the entire programme. There is no extra colour writer.

For a control register in equal superposition, do the pickup before the dwell on one arm and afterwards on the other. With terminal low-line selection let x and y denote their accepted amplitudes. The four counters measure |x±y|²/4 and |x±iy|²/4. Their two signed differences divided by the sum of the first pair give exp(iQt), with Q=E_N−E_P. The independently bounded energies fix the first branch at one action. Squaring predicts the held reading at two. The inverse comparison reverses the phase. [Full-word propagation](pulses.py) uses 22,680 sharp words per endpoint. With monitored groups the compressed pickup has entries 2/9 at (0,2) and (2,0) and zero elsewhere. [Finite repetitions](blocks.py) keep the probability lost to rejected tests. The apparatus supplies the coherent switch and the phase reference.

## What the exterior costs

On an independent calibration replace the target by the same alternating three-pair colour singlet at fixed weak positions. Use ccL, ccL, Ucc followed by exterior U. Change the first L and exterior U by pickup at site 2 with the same turn. Each pair of colours still returns odd. Every internal unlike weak-colour exchange still has odd mean 1/2. These are sharp-placement means, not stationary lines. The two internal sums of squared electric readings are both 16. The exterior pair goes from (0,0) to (2,−1), costing **5/18**. [Five matching blanks](readings.json) obey both price matches. Replacing either exterior word onto the next enrolled branch with a vacancy at station 9 writes zero for U and three for L. At stopped contacts this adds 9/18 to the positive price and changes none of the target readings.

For [the paper's mass question](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1954), let a denote the physical target difference in a specified rest reference, and d the full exterior difference, including the cost of the charged product relative to the neutral input and any remaining interaction corrections. If the closed reading satisfies Q=a−d and d≥0, the positive Q proves a>0. On this stopped work meter the separately measured d is 5/18. A physical identification of that complete d is a further premise. For example, adding an offset λ per lower relative to an upper adds λ to both a and d. Every whole-chamber record here is invariant. An offset proportional to conserved charge is already sufficient for this ambiguity. The measured aperture costs and signs are meaningful without assigning them an isolated-particle rest mass.
