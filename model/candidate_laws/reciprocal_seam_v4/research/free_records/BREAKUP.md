# What keeps a neutral cut together?

**A vacancy costs no electric work at a neutral cut. It still changes the exchange reading.** At contact two inward moves are blocked. A suitable declining amplitude for the number of intervening vacancies lowers the mean exchange work below the best price of freely separated fragments. The effect is already in the [continuous two-holder interaction](../continuous_repair/README.md).

[Question and choices](PLAN.md) · [Integer checks](split.py) · [Receipts](split.json) · [Direct exchange tests](test_checks.py) · [Scalar proof](Join.lean)

## What observers compare

On the [456 enrolled seats](README.md#preparations-and-replay), the holders count occupied seats in order after a fresh release. They compare the two outer addresses and the alternating colour signs. Other copies measure the electric squares and the minus frequencies of the contact exchanges. These give the mean H in the inherited phase units. A third preparation puts one vacancy farther between fragments with identical internal profiles. Every run counts. The time comparisons use each holder's matched exposure since release.

C denotes a colour slot, L a lower and U an upper. Use the 48 signed colour orders of the [three-pair singlet](../tie_code/study.py). The positions of the three weak labels in each nine are fixed here. Each consecutive triple of occupied ranks has two colour slots. P includes a **mobile tenth lower**. This is a result about that entire neutral system. A claim about P alone would require an independent accounting for the tenth stock.

| Ordered input | Only neutral split | Free fragment sum at least | Joined trial at most | Same trial one vacancy farther apart, at least | Probability of span ≤96 through 32 intervals, at least |
|---|---|---:|---:|---:|---:|
| N, CLC CCU CLC | CLCC / CUCLC | .3994703 | .3695484 | .7775471 | .05708 |
| P with L, CUC LCC CUC L | CUCLC / CCUCL | .6286114 | .5971068 | 1.0051054 | .02226 |

The free comparison allows arbitrarily large clean paths with no discount from a wall. The joined trial fits inside the finite 456 seats, with both outer moves available. Its mean lies below every freely separated channel in **that order**. At least some weight must lie below the free threshold. The probability bounds for seeing the whole group together are conservative. They do not establish high retention. The prepared colour sign survives exactly because the interaction acts identically on the colour permutations and singles cannot pass on a path.

The [earlier test](../continuous_repair/GROUPS.md#a-bound-on-separating-intact-groups) bounded separation at the two triple boundaries. The calculation below also covers a cut **inside** a triple. No conclusion about binding on a graph that lets stocks pass, the observed formation rate, or a quark assignment follows. The [particle argument](../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex) at § rs-bound and the [finite occupation bridge](../../../reciprocal_seam/openwave/row_13/BindingBridge.lean) separate an energy comparison from the identification of its constituents. Here the energy comparison and a size estimate are derived anew.

## Derivation from the two-holder moves

Work throughout with zero exterior readings and no double or written collar. A single exchanges with a vacancy. Two singles cannot exchange. Let q be charge in thirds, Fᵢ its prefix sum and mᵢ the vacancy count between occupied ranks i and i+1. A neutral ordered word has

    D = D₀ + Σ Fᵢ² mᵢ/108,       D₀ = Σ Fᵢ²/108.

Every charged cut costs an unbounded amount as separation grows. For a zero cut j, each side is neutral. Let its independent fragment energies be the infima Eₗ and Eᵣ over normalized finite packets on a path extended by empty seats at both ends. An isolated singleton of charge zero has infimum zero.

At zero translation phase use relative amplitudes u(m). Define Aᵢu(m)=u(m+eᵢ), and A₀=Aₙ=I. The kinetic form is

    K = g Σᵢ₌₁…ₙ ‖(Aᵢ₋₁−Aᵢ)u‖²,       g = π/4.

To see this, count one rightward vacancy exchange per unordered edge. A move of rank i converts a vacancy after i into one before it. At an end one of those gaps is exterior. This gives the indicated difference, including the missing move at a closed gap. For an arbitrary finite packet take the norm over first addresses at each relative position. The reverse triangle inequality on each edge, including the translation of the first address, gives the relative form as a lower bound. Conversely, broad finite envelopes approach this price on every fixed finite relative trial. Nonnegative amplitudes suffice by the same norm inequality.

There is a useful stronger statement. On any packet supported on mⱼ ≥ 1 at a neutral cut the price is at least Eₗ+Eᵣ. Extend mⱼ by zero amplitude to all signed integers. Both inward moves exist on the support, including the step from one vacancy to zero. In the kinetic form the shift of the extended coordinate is unitary. Taking norms over this coordinate replaces it by I in the two adjacent differences and only lowers the other terms. The remaining form is the sum of the two independent fragment forms, bounded below even for correlated fragments. A sequence separating in probability has the same lower limit, since the missing two moves cost at most 2g times the probability of zero gap. More than two fragments cannot beat a binary threshold at one of their cuts.

## Joining at every zero cut

Take nonnegative normalized finite fragment trials u,v and let a,b be their overlaps with the shift in the last left and first right internal gap respectively. Use overlap 1 for a singleton. Insert the normalized amplitude w(k) proportional to L−k for k=0,…,L−1 in the separating gap. Write Z=Σᵢ₌₁…ᴸ i². Then w(0)²=L²/Z and 2(1−⟨w,Aw⟩)=(L²+L)/Z. Expanding the two changed differences gives the exact saving

    g [(2−a−b)L² − (a+b)L] / Z.

Moving this taper one step away adds 2g L²/Z. The electric reading stays fixed. For two neutral singleton stocks a=b=1, the saving is negative and the free floor is zero. This control rules out a universal discount for putting any two groups together.

Why must a charged neighbour help even for fragments optimized independently? Suppose the left rank touching the cut is charged. Reverse left and right if necessary. The adjacent internal gap has coefficient c=F²/108 ≥ 1/108 because that fragment is neutral. Put A equal to its shift, S=A†, P the projection to gap zero and B=I plus the next shift inward (2I for a two-stock fragment). The two kinetic terms involving A contain g(2A†A−A†B−B†A). Since [A,S]=P and [m,S]=S,

    [H,S] = c S + g(2 S − B†)P.

Along finite nonnegative trials with energy tending to the fragment infimum E, the expectation of this commutator tends to zero. Indeed H−E is a nonnegative form on finite trials. Apply its Cauchy inequality to (u,Su) and (Au,u). The u factor tends to zero in this form. The shifted factors stay bounded because K≤4gn and one shift changes the electric cost by at most c on the surviving entries.

Write u₀,u₁ for the first two slices of that gap. Since B commutes with P and has norm at most two,

    c a ≤ 2g (‖u₀‖² − ⟨u₁,u₀⟩) + o(1)
        ≤ g (‖u₀‖² + ‖u₁−u₀‖²) + o(1)
        ≤ 2g (1−a) + o(1).

The last step sums the squared consecutive differences and the initial square. Thus sufficiently good trials obey a ≤ 170(1−a)+.001. With L=360 the [Lean proof](Join.lean) verifies a strict margin above .0000017 after allowing .0000001 excess on each fragment. The broad translation envelope can approach this relative price arbitrarily closely. This is an infimum comparison. The 360-gap argument alone gives no finite 456-seat witness.

The [enumeration](split.json) covers 90 zero cuts in 81 N orders and 72 in 81 P-with-L orders, counting each order once. Every cut touches at least one charged stock. Other proper cuts have a nonzero prefix. This proves a strict variational separation **separately in every ordered sector**. It does not place a coherent mixture of the 81 preparations below the lowest threshold across different sectors.

## Two finite witnesses

For the two inputs above, both fragments have only charged internal gaps. Keep the weighted sum Σ Fᵢ²mᵢ at most 36 for CLCC and CUCLC, 56 for CCUCL. To bound the independent infima from below, drop edges crossing this cut in the **quadratic form**, removing their diagonal contributions too. Exterior gaps alone then cost at least (cut+1)/108 beyond D₀. In the interior use g ≥ .785398 and a strictly positive integer vector z. A row check Hz≥λz proves the lower bound. Subtracting the diagonal ratios (Hz)ᵢ/zᵢ from the form leaves a sum of g zᵢ zⱼ |uᵢ/zᵢ−uⱼ/zⱼ|² over edges. The certified excess floors are .13447, .14463 and .25250 in the order above.

For the upper bound restore every outgoing diagonal, including leakage. Generate a separate integer vector for each fragment. The eigensolver proposes vectors only. The inequalities and overlaps are then evaluated using integers and fractions. Insert L=10 at the neutral cut. For first occupied address x, multiply by max(0,64−|x−x₀|), setting x₀ equal to the empty left guard plus 63. The extra kinetic price is 2g times the first left overlap times 64/(2Σᵢ₌₁…⁶⁴ i²−64²). Use g ≤ .785399 on the full nonnegative kinetic form. [The literal replay](test_checks.py) checks the taper, translation penalty and shifted control by summing physical charged moves in a smaller two-fragment example.

## From energy to a terminal size

Subtract the base D₀. Let T denote the certified excess floor, m the neutral gap and s the sum of all other gaps. Partition the packet by cos θ and sin θ with θ=(π/2) min(1,m/M). The sine part costs at least T per unit weight by the separation inequality. Partition the cosine part again with angle (π/2) clamped linearly from zero to one as s runs from K=⌈108T⌉ to K+N. Its sine part costs at least T by electricity. The remaining part has m<M and s<K+N, hence lies in the stated aperture.

For each partition the sum of energies exceeds the initial energy by at most g times the sum over edges of the squared angular difference times the product of the absolute amplitudes. This follows by expanding the edge squares and using 2(1−cos θ)≤θ². At most four directed moves from one placement change m, and at most eight change s. Bounding the product by the mean of its two squares gives total error at most

    loss = g (π/2)² (2/M² + 4/N²).

Thus for the actual aperture probability p, D₀+T(1−p) ≤ ⟨H⟩+loss. The [scalar implication](Join.lean) and [receipt](split.json) use (M,K,N)=(22,31,36) and (22,43,23). Conservation applies for any specified stop on the extended path.

For the finite open path the nearest end has at least d=120 or 109 empty seats initially. To reach it one outer rank must cross d successive address cuts. At each cut the off-diagonal block is a partial matching of norm at most g. Integrating the amplitude entering the next region under its own unitary dynamics bounds the norm there by (gt)ᵈ/d!. Comparing the open path to its extension adds at most one missing diagonal and one missing hop per end. Integrating again gives a norm difference at most 4(gt)ᵈ⁺¹/(d+1)!. A projector probability on normalized vectors changes by at most their norm difference. Through t=32 this correction is below 3×10⁻²⁴ for either input. No reflecting wall funds the reported margin.
