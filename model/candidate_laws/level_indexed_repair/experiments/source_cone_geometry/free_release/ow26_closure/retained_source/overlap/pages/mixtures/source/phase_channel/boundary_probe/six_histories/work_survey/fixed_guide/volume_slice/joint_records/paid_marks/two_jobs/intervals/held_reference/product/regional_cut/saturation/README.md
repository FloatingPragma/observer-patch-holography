# What Z’s acknowledgement says about a full record stock

**2a and 2b · OW-19.** At width 5 on the Level 202 patch, Z can read the **first change of joint entropy** from the dates of paid acknowledgements once the allowed preparations are known. Changing which preparations are allowed can reverse the sign. This is a comparison of [archived jobs](../../../../../README.md) with supplied ensemble weights.

## Which records count?

Take the [causal past](../README.md) of Z’s 17th receipt and, separately, of its paid acknowledgement. Count each distinct tuple of compact local issue and receipt prefixes once. The 16 scripts give **nine** such tuples at either stop. Each donor and writer together distinguish three outcomes on their side. Call these 0 and 1 for an early job with that writer bit, and 2 for a late job with writer bit 0. At both stops the two sides together distinguish the nine tuples. Script labels, grant grouping and later pages are outside this comparison.

At receipt 17 take the two writers as the inside. At acknowledgement take Z and its three neighbours. Either inside distinguishes the same four answers *XY*. At acknowledgement Z’s word alone does so, as do the neighbours jointly. Z’s receipt number *D* = 20 + *X* + *Y* merges 01 and 10.

## Two choices that reverse the sign

Choose a menu of *N* distinct tuples, weight them equally, then change each weight by its listed coefficient times ε, with |ε| < 1/9. In the first two rows add to 01 and 10 and subtract from 00 and 11. In the last two rows add to 01, 10 and 22 and subtract from 02, 11 and 20. These labels name the **side outcomes** above. Leave all other weights fixed.

| Menu | Counts *d* by answer 00, 01, 10, 11 | Entropy slope in nats |
|---|---|---:|
| Both jobs early or both late | 2, 1, 1, 1 | ln 2 |
| At least one early | 3, 2, 2, 1 | ln(3/4) |
| Six tuples 01, 02, 10, 11, 20, 22 | 3, 1, 1, 1 | ln 3 |
| All nine | 4, 2, 2, 1 | 0 |

The [finite stock bound](../../../../../../../../../../../../../../../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2344) is saturated at each reference because *p* = *d/N*. With *S* the entropy of the inside answers and *K* = ∑ *pᵢ* ln *dᵢ* the mean log count of exterior completions, *S* + *K* = ln *N* there. All four changes give *p′* = (−1, 1, 1, −1), so

**S′ = −K′ = ln(d₀₀ d₁₁ / (d₀₁ d₁₀)).**

The score −ln *pᵢ* at the reference depends only on *D* since *d₀₁* = *d₁₀*. For the first menu it is ln 5 minus ln 2 whenever *D* = 20, and ln 5 otherwise. Z can use the change in the mean of this fixed score. Taking the entropy of the three dates would lose the distinction between the two middle answers.

Every change keeps each side’s distribution fixed. Every individual station’s complete prefix law therefore stays fixed at receipt 17. At acknowledgement only Z’s changes, with date slopes (−1, 2, −1). Every station’s expected count of every byte remains fixed, including Z’s. The six and nine menus even agree on the baseline individual laws at those same stations because each side is uniform in both.

## The area test

For the first menu all eight archived [acknowledgement surveys](../books.json.gz) give work area 1.42686784 and work volume 0.08548940. Thus *S′ + ηA′* = ln 2 for every gain on this ruler. More generally, the first two menus vary the same four tuples identically. Any mean of a fixed per-tuple area reading has the same slope on both. If volume is held in both, [stationarity](../../../../../../../../../../../../../../../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2519) would demand opposite signs for that slope for positive gains. The second menu includes mixed schedules without an acknowledgement survey here.

This tests a choice of record stock and linear averaging. A physical apparatus might select one menu or use further records. Proper volume, the area calibration of *K*, and the link to gravitational effects on motion and light remain open. The counts alone supply no excess-gravity prediction for OW-19.

Run `python3 -IBS read.py` here. The [replay](read.py) uses the archived books and the standard library. Equal weights and their variations are mathematical preparations, with no claim of natural sampling.
