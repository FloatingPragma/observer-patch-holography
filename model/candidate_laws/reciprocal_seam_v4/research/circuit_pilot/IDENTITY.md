# Can the observers pick out the companion?

**Yes for the two test preparations under their specified calibration.** The observer can use the ordered charges and signed electric readings without receiving a label for the companion. Across the wider family some alternatives remain indistinguishable. Even for the two resolved examples the whole-ten energy difference can change sign with the preparation.

[Collider replay](pilot.json) · [Independent dictionary](labels.py) · [Weights and certificate](labels.json) · [Circulation control](circulation.py) · [Prices](circulation.json) · [Scalar proof](Order.lean) · [Direct checks](test_pilot.py)

## A comparison with no nominated address

Take the [twelve-seat circuit](README.md#the-actual-operations) and the same charge orders as the [breakup test](../free_records/BREAKUP.md). C is a colour, L a lower and U an upper. The nine consist of three consecutive triples on occupied ranks, each with two colours and one weak stock. Here both examples include a mobile companion. The neutral nine have an extra upper. The positive nine have an extra lower. Each full input has zero charge. Use the following two complete orders.

    N with U     CLC   CCU   CLC   U
    P with L     CUC   LCC   CUC   L

The instrument knows the preparation family, including the initial signed incoming reading h at the beginning of the nine. The terminal holders do not get the origin, orientation, companion address or class. They report occupied positions, charges in thirds and the intervening electric readings. A vacancy has zero divergence, so the electric reading stays constant across a gap. They test every possible omitted weak stock and both directions around it. The gap from that stock towards the first triple must carry h in the proposed direction. Every triple must have exactly two colour slots. The three cut differences are then (−1,+2,−1) for the first example and (+2,−1,+2) for the second, in thirds. The total of the nine is 0 or +3. Keep every surviving assignment, including ties.

A single step into a vacancy moves the intervening link reading with the rank boundary. It cannot exchange the order of occupied stocks. No double or reverse collar is present. The cyclic sequence of charges and following gap readings therefore persists. A detector successful on that sequence works at any subsequent stop on the same path of operations. Both implementations check every reachable configuration. At h=0 each input has just one companion and class on all 660 configurations. Changing the starting address, reversing the chart with the link signs reversed and moving the vacancies do not change the prediction. These are reachable records in an exact finite comparison, not independent experimental samples.

At h=−1 the positive example still has one answer. The neutral example now also allows omitting the lower at the eighth occupied rank of the original order. A second comparison distinguishes the two possibilities.

## What the colour comparison adds

Use the [three-pair preparation](../tie_code/study.py) on the six colour slots. On independent copies compare each of the fifteen pairs for odd exchange. The three appointed pairs are odd with certainty. The other twelve have zero mean swap and odd probability one half. These are ensemble comparisons. Reading all fifteen incompatible signs on a single copy is unnecessary. In particular a single odd click cannot identify the pair. Calibrated comparisons are required at the recovered addresses.

For each of the three certain pairs, the holders can also ask which colour is absent. Compare two answers at a time in the ordinary and Fourier bases. The [two-contact calculation](../../../reciprocal_seam/openwave/row_13/colour_selection/collisions/README.md) identifies the common signal on the specified odd subspace. The [independent enumeration](labels.py) checks all 48 signed terms and the same tensor in every weak order. All six missing-colour collision probabilities vanish. This is the supplied determinant's prediction. A symmetric within-pair source fails the first test. An independent odd pair detached from the others cannot give the zero collision sum in both bases. Free evolution acts identically on the 48 terms in an ordered description. The two example words have no shorter charge period, so their ranks can also be aligned without tracking a circulating colour permutation.

Require the three pairs of a proposed grouping to agree with the observed pairs. This removes the extra name on the h=−1 neutral example. For the 81 orders of each class with the companion at the end and h=0, the [two enumerations](replay.py) give the following squared weights out of 162 per class. “One name” here still allows two companions in that class.

| Comparisons supplied | N unique | N one name | N both names | P unique | P one name | P both names |
|---|---:|---:|---:|---:|---:|---:|
| Charges alone | 54 | 8 | 100 | 54 | 8 | 100 |
| Charges and electric gaps | 126 | 18 | 18 | 136 | 17 | 9 |
| Charges and pairs | 72 | 8 | 82 | 72 | 8 | 82 |
| All three | 150 | 2 | 10 | 156 | 1 | 5 |

The two codes are tested term by term on repetitions of an identified order. A coherent superposition of indistinguishable orders requires a separate joint measurement. The [earlier ten-stock ambiguity](../free_records/README.md#14--who-can-name-the-companion) allowed insertion anywhere and used a different reader. Inserting the companion in the interior can violate the consecutive-triple preparation. The all-position counts include rejections. The changed-reading control shifts the actual incoming field by one unit while the reader still expects zero. It rejects a majority of the sources.

The [breakup calculation](../free_records/BREAKUP.md) established a strict price advantage on a path in fixed orders. On that same path the P-with-L witness has the above unambiguous assignment when the end-to-start reading is the specified zero exterior. Its total 96-seat probability bound therefore applies also to that assignment. The N witness there has nine ranks and no extra upper. With the two ends fixed, the neutral triple cuts and the three calibrated odd pairs persist there too. The small closed-loop replay is a distinct test. The ten-stock P bound includes its companion. Neither calculation establishes independent breakup of the positive nine with an independently identified asymptotic return, nor identifies a physical quark by its charge fraction alone.

## An exact ordering result for the whole ten

Use a cyclic rank description with an occupied first address and the ten following vacancy counts mᵢ. At fixed h the electric price is

    D = Σ (h+Fᵢ)² (1+mᵢ) / 108.

Fᵢ is the cumulative charge through rank i. The common kinetic operator moves a vacancy by one rank in either direction. It is invariant under cyclic relabelling and reflection, with the first address transformed along with the ranks. The minimum can be taken at zero translation phase. Taking norms over first addresses only decreases the squared differences. Constant translation amplitudes attain that lower comparison on a finite ring.

At h=0 cyclically shift the neutral squared prefixes by one rank. Subtracting them from the positive squared prefixes gives

    (1,0,0,0,0,0,3,0,8,0).

All entries are nonnegative. Transport any positive trial profile to the neutral order by relabelling. The kinetic price is unchanged and the electric price falls by at least 12/108. In particular the lowest full P-with-L price exceeds the lowest full N-with-U price by at least 12/108 for every circuit length admitting the ten ranks. The proof does not need a fitted exchange strength.

The wider result compares means of the **individual ordered minima**, with weights given by the source. Repeat each weak order by its squared integer amplitude, giving 162 units in each class. The [certificate](labels.json) matches every N unit to a distinct P unit with a rotation or a reflection. For the stored triple (j,d,k) reverse the N gap list if d=−1, then rotate right by k and compare with P unit j. [The independent check](test_pilot.py) verifies all 1,620 inequalities and the permutation. The arithmetic mean of the ten squared-prefix sums is 21 for N and 43 for P. Consequently the weighted P minimum exceeds the weighted N minimum by **at least 22/108**. [Lean](Order.lean) verifies the scalar implication from nonnegative matched differences to the averaged bound.

This argument concerns the ordered charge sectors with ordinary cyclic motion. If a shorter periodic word has multiple lifts, a positive minimum invariant under its deck permutations is available by summing the relabelled positive minimum vectors. No internal sign boundary condition is imposed. Coherent combinations between sectors, a separately selected translation character or additional gauge holonomy would require their own check. The result is a bound on an explicitly defined ten-stock comparison.

## Change only the incoming reference

The incoming integer h is conserved by this vacancy dynamics. It cannot relax during a run. Compare fresh preparations with one common h, or let a source choose the cheapest h separately for every word. The price grows pointwise outside the interval from −max F to −min F. This makes the [integer search](circulation.py) exhaustive. Each circuit uses its full ordered relative matrix. The ten-seat case is the immobile control. In the last column the two source classes have equal prior weight when choosing the common h.

| Seats | N minus P at h=0 | At h=−1 | Cheapest h per word | Cheapest shared h |
|---|---:|---:|---:|---:|
| 10 | −.203704 | +.074074 | −.003544 | −1 |
| 11 | −.221707 | +.081054 | −.003893 | −1 |
| 12 | −.238468 | +.087746 | −.004238 | −1 |

The common minimum returns the desired sign. Its selection uses the initial rank convention and the chosen mixture. There is no evidence that an uncontrolled source prepares that common flux, or that the entire difference belongs to the nine.

A sharper control on the two examples explains the ambiguity. Rotate the complete N charge word by two slots. The result is exactly the complete P charge word. The N electric prefixes at zero rotate into the P prefixes at −1. The two generators for charge and motion are then identical after relabelling. On the 12-seat circuit each example at its own cheapest integer costs .14407312. The six-colour wave shifts by one colour slot. The two normalized tensors have overlap 24/48, so a prepared pair correlation can distinguish them statistically. Their charge and motion energies cannot price that difference.

The next independent issue is a reference that can measure the contribution of the companion and electric return separately on the same identified preparation. The [previous recoil comparison](../../../reciprocal_seam/openwave/row_14/independent_mass/README.md) explains why an effective curvature alone cannot supply that reference.
