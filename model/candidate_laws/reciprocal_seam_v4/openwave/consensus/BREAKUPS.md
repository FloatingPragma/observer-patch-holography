# Can the three groups be priced below every breakup?

**For any one of the seven registered matchings on this path, two widely separated neutral fragments attain the lowest possible price of the entire ten-stock inventory.** Each fragment separately passes a three-colour determinant test. No preparation of these stocks can read strictly below both fragments in that comparison. The result includes weak rearrangements and release of the companion. Restricting separation to three intact groups misses this channel.

[Row 13](../row_13/README.md) · [Published test](https://github.com/openwave-labs/openwave/blob/43a8491195102d0313f08cfff7d0ba50e6bbec13/MODELS.md) · [Calculation](breakups.py) · [Witnesses](breakups.json) · [Independent checks](test_breakups.py)

## Readings and the absolute lower bound

Use the same 457 enrolled path owners and [signed ten at indices 347–356](GAP.md). The two prescribed sources have six colours C, two uppers U and two lowers L including the companion. Hold the exterior at zero and park the faces. Every observer identifies the matching by its continuing record count from the agreed release. On separate terminal copies read the oriented electric fluxes F in thirds and the odd frequency of every active whole exchange S, including its electric write. The [registered generator price](../../SPEC.md#switching-contacts) is

    H_M = Σ F² / 108 + g Σ_active (I − S),        g = π/4.

The exchange mean is 2g per unit odd frequency. Work units multiply these prices by six. The formula concerns the released path with fixed exterior. Other enrolled links on the sphere do not supply interactions during this test.

A cut reports the total signed charge to its left. Each charged stock contributes either +1 or −3, both congruent to 1 modulo four. After the eight charged arrivals in order the squared fluxes must therefore be at least

    1, 4, 1, 0, 1, 4, 1, 0.

If the last stock is at the endpoint the final zero is the exterior reading. Every extra vacancy or upper contributes a nonnegative amount. This diagonal inequality holds for every arrangement and hence every coherent preparation. Each exchange contribution is positive semidefinite. Thus **H_M ≥ 12/108 = 1/9**, or **2/3 in work units**.

For comparison the first matching touches local bonds 1, 3, 6, 8, indexed from zero within the ten. For both signed launches the four mean swap signs are −1, −1, −1 and 1/18. The mean squared flux sums are 21 for N and 43 for P. This gives mean generator prices **5.648598** and **5.852302**. The bound below uses an attainable minimum and therefore applies even to a different coherent preparation with a lower mean.

## How the fragments attain the bound

Use two disjoint five-site intervals. In each take three colours in their alternating combination, one lower and one upper. Form the equal plus combination of C L C C and C C L C, preserving the order of the three colours in both terms. Put U either first or last. Each term is neutral and has squared flux sum six. Its internal L–C exchange between the two orders has sign +1. Choose intervals where this is the only active contact touching the five or where all five wait. All remaining contacts act on two vacancies.

On the first matching the left interval runs from owner 1557807075 to 1557806889 and the right from 1557804352 to 1557806850. There are 439 vacancies between the fragments. Both middle contacts are active. Each sign and every squared flux used in the price have sharp values. The product is an eigenpreparation at the lower bound. Reversing the relative sign on one active pair adds exactly 2g at unchanged sharp loads and fluxes. Copying which order and ignoring the copy adds g. A detector resolving just loads and signed fields cannot certify this minimum.

| Matching | Empty sites between intervals | Increase at next switch, in units of g |
|---|---:|---:|
| 1 | 439 | 11/2 |
| 2 | 434 | 4 |
| 3 | 443 | 3/2 |
| 4 | 435 | 3/2 |
| 5 | 409 | 3/2 |
| 6 | 371 | 3/2 |
| 7 | 402 | 1 |

Each row is a **separate preparation** for the indicated comparison. The [full-path test](test_breakups.py) checks both sign conditions on all 144 terms of each product with the original flux-writing swap. The terminal probabilities are unchanged during that single visit. Read the next set of signs on separate copies at the same boundary to obtain the displayed generator changes.

## Does a symmetry exclude these products?

The original intact charges in thirds are (2,−1,−1) with companion 0 or (−1,2,2) with companion −3. Over all ways of putting one or two *whole* groups on one side with either companion assignment, absolute flux is 1 or 2 for N and 1, 2 or 4 for P. Holding that order and extending a gap adds at least one squared unit per link. A neutral fragment here instead contains three colours, not an integer number of two-colour groups.

The following **booked comparison** starts with the actual signed launch and counts every attempt.

1. Read only the charged positions and signs. The initial occupied interval is known, so zero at an occupied position means U. Each of the 81 charge patterns of either source leaves the same 48-term colour tensor up to normalization and sign.
2. Test whether the first three colour ranks and the last three each pass the alternating projector. The [determinant overlap](../../research/group_records/SEPARATION.md#why-one-third-passes-at-the-first-opening) has squared magnitude 1/3. The calculation checks it independently for each charge pattern.
3. Route these two colour triples with one L and U each into the indicated intervals using whole swaps with no marks of the colour names. A fixed ordering of L and its adjacent colour has overlap squared 1/2 with the plus combination. Apply the two even projectors. Total success is **1/12**. The selected product meets the floor.

Adjacent swaps generate every required permutation. The determinant projectors are signed sums of those permutations and the plus projectors are (I + S)/2. Thus any subspace containing the source and closed under these charge projections and booked swaps also contains the selected product. This rules out protection by a common invariant of that full menu. The route uses supplied controls and filters. It does not measure their cost, a spontaneous escape probability or a symmetry restricted to the unattended periodic evolution.

## What changes on a full sweep?

No launch stays at the absolute floor for all seven successive visits. Equality requires support on the minimal flux words and sign +1 for every active swap. Evolution at this minimum adds only a common phase. Attaining it through the sweep would fix the same vector under all adjacent transpositions because every path bond acts once. Every occupied word can be permuted to one beginning with two lowers, which violates the minimum. Invariance would assign it the same amplitude. This eliminates every word, and the same argument applies to each component of a mixture.

The [finite gap price](GAP.md) survives for its specified cuts. The result here excludes a strictly positive separation margin from any individual matching price on the compensated ten, even in the total six-colour singlet. A bound on the full changing programme would need a common energy accounting for switches, or a direct dynamical persistence argument against free fragments. A nine with a permanently external companion is a different experiment. No free decay, absence of binding in every description, identification of light quarks or change to row 13 follows.

## Replay

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the wiring. The preparations are simulated follow-ups. From RER, omit `--mounted` for the deposited contacts.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.breakups --mounted
    .venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/consensus/test_breakups.py
