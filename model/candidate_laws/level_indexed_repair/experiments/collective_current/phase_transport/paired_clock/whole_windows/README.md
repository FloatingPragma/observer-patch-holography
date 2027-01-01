# What survives the reflection test?

**2a and 2b · Level-indexed repair v0.1.** Two neighbours recover one bit of the opening in **1,152 of 1,152** comparisons. That reading stays fixed even when the timing of the moving pair changes. On the bounded Level 202 trains there is a stronger restriction. Any fixed reading of the payment intervals below that changes with time fails a necessary test of stationary positive Euclidean transfer. The exclusion applies to nonlinear functions of the entire interval as well as to [two particular loops](../loop_test/README.md).

## A frozen reading on two local books

Take A and its neighbour N at chart position (−1,−1). At A’s credits c = 3, 6, …, 27 find the last payment A received from N. Match by ordinal on that directed contact. N reports its own credit n immediately before that issue. No third reader or common date is required. The comparison uses the opening convention for both local count origins.

| Panel | Complete Level 5 (A, N) | Bounded 202 (A, N) |
|---|---|---|
| Original orientation 1 | 2034, 2039 | 65180, 65183 |
| Additional orientation 0 | 2034, 1941 | 65180, 65171 |
| Additional orientation 2 | 2034, 2045 | 65180, 65157 |

On every comparison A received that payment within its latest three receipts. The difference **c−n** equals one if the fourth train position was filled (bit 8 of the preparation mask), zero otherwise. The 32 [original masks](../circuit_train.json.gz) include all sixteen pairs differing only in that bit per level. Each [additional orientation](../return_phase/held.json.gz) uses sixteen masks per level. The bit was identified retrospectively. Repeated readings on related preparations carry no independent sampling interpretation.

Under equal weights on 19, 22, 25 and 28, the reading is respectively 0, 0, 1, 1. Across the four starts it has variance 1/4, and every lag has the same covariance 1/4. Treated as a scalar label, its entire process is reproduced by keeping a random bit fixed, with transfer eigenvalue one. This gives no finite decay energy. The source sets the bit. It is a control for retained information about the preparation.

## Which complete intervals repeat?

Use the [85-book comparison](../loop_test/README.md) from immediately after A’s credit c up to and including its credit c+w. Require c and c+w among 3, 6, …, 27. Keep every event both reachable from the first entry after the opening cut and able to reach the closing receipt, allowing equality. Only paths witnessed in the panel count. Compare all local words by observer, issue or receipt, chart side, carried tag and local credit minus c. Match whole payments by directed ordinal before restricting to the interval. Keep their endpoints and positions in the restricted words. A boundary entry stays in its local word even if the other endpoint is absent.

For widths w of 3, 6, 9 and 12 credits compare every such interval to the one starting twelve credits later. There are respectively four, three, two and one comparisons per preparation. All cuts exist in every book used. No duration is assigned to a payment.

* On bounded 202, **640/640** interval pairs match exactly. On whole Level 5, **80/640** match.
* Add the received marks of both reader registrations on matched copies, subtracting c from each positive received mark and recording absence separately. On bounded 202, **456/640** now match. All failures involve the first cut. Starting at c ≥ 6, **384/384** match.

The comparison omits absolute dates and ticket numbers, earlier external memories and unobserved exterior paths. A function of those extra inputs needs its own test.

## The finite implication for positive transfer

Let one translation mean three credits at A. Choose any fixed scalar function f of these windows, a width of 3, 6 or 9 and any probability weights on the tested 202 preparations. With marks included, start at credit 6. Otherwise start at 3. Both lags 3 and 4 use disjoint windows. Write fᵢ for the reading after i translations and Cᵢ for the mean of f₀ fᵢ. Exact repetition gives f₄ = f₀ in every preparation. If the process is stationary,

    C₄ − C₃ = E[(f₄ − f₃)²]/2 ≥ 0.

A stationary positive contraction advancing a reflection-even scalar requires C₃ ≥ C₄. Indeed the disjoint sequence starting at lag 3 would have C₃₊ₙ = ⟨v,Tⁿv⟩ with 0 ≤ T ≤ I. This requires the reflection and translations to use the stated cuts. Equality forces f₃ = f₄ almost surely. Stationarity carries this equality to every adjacent pair in the tested window. Thus only time-constant readings survive. A width of twelve provides too few disjoint comparisons for this argument.

An involution mixing a **closed** finite family of readings does not remove the obstruction. Resolve the family into even and odd linear combinations under the involution. For an odd combination, the reflected product at lag four is minus its mean square by recurrence. Positivity forces it to vanish. The even combinations satisfy the preceding proof. A permutation of finitely many outcomes acts linearly on the indicators. This does not cover a reflection into additional unmeasured variables.

For the first loop square and equal weights on the four starts, C₄−C₃ = 1/4. Any fit satisfying the required ordering misses at least one of these raw moments by at least 1/8. The [reader](check.py) also checks a decaying two-state chain and a frozen control. All results concern this finite grid and these preparations. Other clocks, other preparations and real-time oscillations remain open.

Run `python -IBS check.py` here with Python 3.11 or later to verify both archives.
