# Two end letters suffice once the class is shared

**The exterior can extend a shared four-class exchange report to eight equally likely records at the uniform reference.** One terminal occupation and both exterior signs cannot do this. Two occupations and just one of the signs can. These statements concern a supplied recording protocol on one copy.

[Exact search](exterior_bins.py) · [Probabilities](exterior_bins.json) · [Independent replay](test_exterior_bins.py)

## 2a · The shared record and its extension

Use the [six holders and matched steady differences](crossing_bit.md) at entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. This is a simulated follow-up. Use the [same five sharp signs](live_bit.md) with supplied preparations, preserving coherence within each result. Record 23,45 before B and 12,34,56 before A, one continuing write later. Then read letters at slots 1 and 2, still before A. Keep every trial. Compare the records afterwards.

Number the five bits in that order, odd = 1, most significant first. Use this **different grouping** from [the first four-letter example](four_words.md). Write xᵢ = 1 for a 4 at slot i and 0 for a vacancy.

| Shared class | Sign words in decimal | Blank mass / 320 | Further record |
|---|---|---:|---|
| 0 | 0,1,3,4,6,7,10,12,18,22,27,28 | 160 | x₁ and [56 even and x₁ ≠ x₂] |
| 1 | 2,5,11,14,16,19,20,21 | 80 | x₁ |
| 2 | 8,9,25,26 | 40 | empty |
| 3 | 13,15,17,23,24,29,30,31 | 40 | empty |

In class 0 the masses of equal and unequal letters are (40,80) for even 56 and (12,28) for odd 56. Hence the bracket splits the 160 exactly. Complementing all letters preserves the three-upper blank, every sign and the bracket, making x₁ fair within each part. Omitting the sign gives 52 against 108. The raw record can be acquired without any feedback. Decoding uses a class shared from the whole panel.

## 1 · Which entropy changes?

Let C denote the class, E the further record, and t = (0,1,2,2). The exact effects give 32 Δ⟨t⟩ = 9 ΔQ on the full four-dimensional matched difference space. The reference surprise is (1+t) ln 2, and log extension count is (2−t) ln 2. Writing δ for first variation from uniform,

    δH(C) = (9 ln 2 / 32) δQ,      δH(E | C) = −δH(C).

Indeed the joint list is uniform on eight labels, so its entropy has zero derivative. At finite change from the blank, H(C,E) − ln 8 is minus the relative entropy to uniform. The conditional entropy can fall below the mean log extension count. The comparison concerns only the indicated labels, excluding any auxiliary log of the full history.

## 2b · Why an extra letter matters

Fix the four blank masses above and require a strictly positive pure exchange slope on all matched directions. Use the [integer residuals](live_bit.md) for t. Within each group of identical rows the blank word mass is constant. Split the groups in two, try all total scores per group (212,625 choices per half) and match opposite residual sums and combined blank score mass 240. Retain every positive gain. In a group of size m and total score j the number of twos runs from max(0,j−m) to floor(j/2). Require mass 80 of twos and a subset of these of mass 40. This fixes masses of ones and zeros by subtraction. Permuting the scores within groups gives **10,080** distinct score assignments, all gain 9/32, with **532** distinct class-0 sets.

* Over all these sets, the best split of class 0 by either exterior sign is 70 against 90. Any binary function of both signs gets at best 79 against 81.
* Allow any deterministic four-way decoding of both signs and one terminal occupation. By complement symmetry, in units of 1/320 conditional on class 0 each of the four sign masses occurs twice. Distribute these eight numbers into four bins. The only sorted totals with maximum at most 81 are (77,81,81,81), (78,80,81,81), (79,79,81,81). The last maximizes entropy. Any larger maximum forces the largest two to sum to at least 162 and the smallest to be at most 79, so gives at least as much inequality by majorization. The sharp shortfall from ln 4 is (79 ln(79/80) + 81 ln(81/80))/160 nats.
* Two exterior occupations by themselves would require all four joint patterns equally likely. The mass of unequal letters misses half by at least 8 of 160 for every pair among 1256.

These limits concern deterministic decoding given C, at the stated reference and appointments. An absolute error below 1/320 per conditional binary rate resolves 79/160 from 1/2 at that precision on both rates. No sampled counts are assumed. The construction neither recovers C from the ends alone nor supplies a physical area, a tensor factor or a volume constraint.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.exterior_bins` from RER.
