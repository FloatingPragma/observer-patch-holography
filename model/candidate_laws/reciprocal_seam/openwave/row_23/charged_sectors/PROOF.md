# The first electric pole and the static reduction

[Readings](README.md) · [Exact basis](operator.py) · [Integer and rational checks](certificate.py)

## What can move on the actual aperture?

Only the ten rim edges exchange material during a dwell. The external writer and receiver enter and return with all stocks restored. Full exchanges permute labels and an odd-exchange generator is a linear combination of identity and dressed exchange. Thus every projector on the target inventory commutes with the complete drive. This also holds for an arbitrary sequence of dwells or an unread measurement of the electric sum. No other loading can contribute to the response from that preparation.

For a single carrier whose forward hop writes q thirds and n = 10w+r, the ten fields have wq−j everywhere and an additional q on the first r edges. The integer j counts forward background turns. Translating n by 10 while taking j to j+q preserves all words. Reflection sends (n,j) to (−n,−j), reversing and permuting the signs of the fields. Flipping q and j together also reverses the signs. The two-vertex response is invariant under this simultaneous reversal. All backgrounds reduce to one class for a colour and two for a lower. An uncharged carrier gives no variable sum. The [first proof](../mobile_response/PROOF.md) covers both lower classes.

With the spare colour at c, lower at l and last field b, Gauss on the other nine sites forces

    Eᵢ = b − 1(i<c) + 3·1(i<l),    S = Σ Eᵢ = 10b − c + 3l.

Omit the lower term for a lone colour. The loading gate provides the compensating exterior flux at site zero. Moving past a partner exchanges the two labels and changes that one field by the incoming minus outgoing charge. There is no hard-core reflection. The configurations are all connected. Cut the last bond and permute along the open chain to attain any placement at fixed b. Place the colour by the last bond opposite a vacancy and swap across it, changing b by one. Reorder along the open chain again. This reaches all integer b. Noninteger offsets, a changed source through another port and a release in a different set of stocks are outside this grammar.

The measured [contact meter](../../../particles/WEIGHING.md) gives eight per unequal unit load squared plus the odd-exchange projector on each rim edge. The electric price is Σ Eᵢ²/18. The resulting H has hop −1/2 between each pair of unlike adjacent words, a diagonal +1/2 per such hop, the load cost and the electric term. These are the existing supplied release terms. Since S² ≤ 180 H as quadratic forms, escape to large |S| costs arbitrarily large energy. Each S has only finitely many placements and the hopping is bounded. Hence the operator has discrete spectrum. The ground vector can be chosen positive, since absolute values lower or preserve each exchange form. A nonnegative eigenvector with a zero site vanishes by the recurrence on the connected graph. A linear combination of two independent ground vectors could be made to vanish at one site. The ground line is consequently unique for each such inventory. Reflection about the loading point reverses S and preserves H. The unique positive ground vector g is even.

## Which poles does the receiver see?

Let Δₐ be gaps above the ground and mₐ the squared matrix elements of S from g. A forward write changes H by 10/18−S/9. The measured odd work is −S/9 and its direct change is 10/9. Differentiating signed whole-turn dwell times at zero as in [the earlier derivation](../mobile_response/PROOF.md) gives the static reduction and its dependence on inverse rise time s,

    R(s) = 1 − C(s)
         = (1/45) Σₐ mₐ Δₐ/(Δₐ²+s²)
         = Re ⟨Sg,(H−E₀+i s)⁻¹Sg⟩ /45.

The factor is twice 1/9 squared divided by 10/9. The inverse at zero uses only the odd subspace. The lowest nonzero m selects the first pole. The strict decrease of R for s positive follows termwise once one m is positive. The half point depends on **all** the weights. The time-domain justification carries over because bounded-degree hops shift S by at most four and the electric diagonal is confining. The drive filter is ground only. The separate doublet used for a clock measurement does not enter this formula.

## Isolating the first two lines

For a lone colour use tridiagonal Sturm counts on −32…32. Cutting the two crossing hops bounds levels from above by restriction. Subtracting 1/2 on each side of a cut gives a lower comparison by positivity of the omitted bond difference. The exterior floor exceeds all tested thresholds. The two counts agree at 16.150, 16.295 and 16.400, giving one, two and three lines below these respective levels.

For both stocks separate the adjacent placements A from the others B. On B there are four load disagreements so H_B ≥ 32. The coupling K between the blocks has norm at most one since each row and column has at most two entries of magnitude 1/2. On A there are two disagreements, two outward hops and one swap within the pair. The principal A matrix is a direct sum of two-by-two blocks with diagonal 17.5 plus their respective electric energies, and off-diagonal −1/2. The exact trace and determinant tests find exactly two eigenvalues below 17.4. Take the representative where the colour is immediately before the lower. For |b| ≥ 8 every field has magnitude at least five before that transposition and four after it, using the explicit formula including the closing bond. Thus the finite test of |b| ≤ 7 covers every lower block.

At t = 17.3 complete the square against H_B−t. The subtraction K(H_B−t)⁻¹K† has norm at most 1/(32−t), and t + 1/(32−t) < 17.4. There are at most two eigenvalues below 17.3 on the full guide. The next checks exhibit both.

## Quantitative certificate

Numerics only propose vectors. The decisive checks round to multiples of 10⁻¹⁴ and use integer arithmetic for every matrix product, including all leakage to exterior sites. The [certificate](certificate.py) verifies the following.

1. Trial squared norms differ from one by less than 10⁻¹¹. Each trial eigenvalue has residual norm below 10⁻¹⁰. Both intervals of radius 2 × 10⁻¹⁰ are therefore occupied. Their centres differ by more than .026. The upper centre is below 16.28 on the colour rim or 17.25 on the mixed one. By the preceding counts they isolate the two bottom lines. The trial vectors are exactly even and odd, respectively.
2. The other spectrum is at distance at least .015 from each trial energy. The norm of the component off the correct eigenvector is at most 10⁻¹⁰/.015. Normalization and sign selection give total vector error below 10⁻⁸. Write v for the trial ground and δ = v−g. Then ||(H−E₀)δ|| < 3.1 × 10⁻¹⁰ and E₀ < 18. Consequently ||Sδ||² ≤ 180 ⟨δ,Hδ⟩ < 10⁻¹². The check ||Sv|| < 2 gives a safe 3 × 10⁻⁶ bound on the error of the transition amplitude. The first line is bright on both preparations.
3. For each tested s the candidate resolvent vector y is exactly odd with norm below 100. The exact residual against the rounded trial energy and Sv is below 10⁻⁸. The true residual is below 1.04 × 10⁻⁶ after including the energy and source errors. The inverse norm on the odd subspace is below 40 by the gap, even at s = 0. Thus the error on the displayed real inner product divided by 45 is below 10⁻⁵, using ||Sg|| < 2.000001. A small imaginary offset used only to propose the zero-rate vector is removed in the exact residual test.

| Quantity | Colour | Colour and lower |
| --- | ---: | ---: |
| m₁ | 3.08635474–3.08637584 | .03723447–.03723679 |
| R(0) | .44854653–.44856654 | .10205091–.10207092 |
| First pole fraction of R(0) | .99752640–.99762977 | .30881628–.30899019 |

By the [enclosed values](comparison.json), the two ends of each quoted half interval give strict opposite inequalities to half of R(0), even at the worst endpoints. The first gap is therefore a measured scale with a nonzero residue in the electric work. Equating it with loss of half of the screening across different inventories fails within this same finite construction.
