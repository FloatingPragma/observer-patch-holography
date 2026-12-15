# Which permutations remove the directional gain?

**For both recurring fields together, only equal weights on all six slot permutations work. For either field alone, four settings suffice and are necessary.** This concerns the mean action on a single launch. It does not specify how two settings should be paired for a covariance.

## 2a · The comparison

Use the [duration calibration](../row_26/action_frame.md) for Level 202 group 4077605815. The supplied apparatus permutes the launch amplitudes among neutral homes 1359201938, 1359201950 and 1359203431, then measures the excess over intact in radians per matched continuing record. Keep the homes, incoming field, exterior and visit order fixed within each panel. Average all answers with probabilities independent of the launch. A relabelling of the final report would not do this.

Let d=(a,b,c) be the measured sharp excesses. The uniform slot is null. In the three-slot basis the real off-diagonal entry between the first two is (c−a−b)/2 by zero row sums, and similarly by cycling. The three cyclic imaginary entries coincide and equal (a−b)/2 by the [time-reversal identity](../row_26/member_duration.md). Every odd permutation reverses that imaginary component.

Write M for the probability average of the permutation matrices acting on d. Two conditions determine whether the gain is proportional to the weight m **for all launches including complex superpositions**.

* Md must have three equal entries, each the mean of d.
* If a differs from b the two permutation parities must each have weight 1/2.

Indeed these conditions give a scalar matrix on the two difference modes, with gain (a+b+c)m/2. Uniform cyclic permutations pass the sharp test alone. The two opposite circular pilots in the difference basis, (1,±i)/√2, then differ by √3 |a−b|, over .018 in both panels. Pilots diluted with an equal-mode mixture retain a proportional gap.

## Why the common weights are unique

The two centred price vectors span the zero-sum plane. For the two rows (a−c,b−c) taken at fields 0 and −1, the determinant is .00026737. It stays between .00016059 and .00037415 at absolute error .0001 per sharp reading. The determinant is affine in each input separately, so [checking all 64 corners](test_slot_weights.py) suffices.

M therefore kills that plane and preserves constants. Every entry must be 1/3. Each entry sums the weights of one even and one odd permutation. Every such pair occurs because their relative permutation fixes exactly one slot. Hence all weights within each parity coincide. Parity balance gives 1/6 throughout. The same distribution is thus uniquely universal over prices obeying the stated time-reversal relation. This proves uniqueness for exact cancellation. Noisy responses still admit a range of weights.

## A smaller control tuned to one field

In both panels c < mean(d) < a < b. Three or fewer settings would put one entire parity weight on a single permutation. The opposite parity must average to its negative on the centred vector. All permuted vectors have the same norm, so every contributor must itself be antipodal. This requires a component equal to the mean, which is excluded.

Put b first with probability (mean(d)−c)/(b−c), otherwise put c first. In either case order the other two uniformly. This gives four settings with the required mean and parity. The probability is .652953 at field 0 and .651702 at −1. Freeze the first choice and change the field. The first sharp answer then exceeds the mean by .00033861 at nominal calibration.

**2b · Scope.** This selects a unique supplied averaging rule if the [affine gain](affine_patch.md) must be independent of centre on both panels. It does not show that repair selects those settings or establish the physical field comparison.
