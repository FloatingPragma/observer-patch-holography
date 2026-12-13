# Can the original two partners still pass the exchange test?

**A repeated whole exchange brings their original sign back exactly every six comparisons.** On the three-holder path the probability of the odd sign stays above .972 at every count, even though the partners cease to be neighbours twice per period. The registered v4 rotation first falls below .94 at count 22. This is a comparison of release rules. The whole-exchange variant has no v4 score.

[Study](study.py) · [Predicted terminal probabilities](readings.json) · [Independent checks](test_release.py) · [Preparation and source hashes](../../SPEC.md#which-clock-and-which-order) · [Earlier review requirements](../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4)

## One setting changes

Start from the same strict write at 16–12 with a double at 12 and vacancies at 16 and 0, both private collar alternatives, the same three continuing records and the same fixed boundary as the [v4 trial](../../SPEC.md#three-terminal-comparisons). On fresh copies at matched counts from release, check both load-one addresses without distinguishing the weak labels. Test the odd sign of exchanging the two occupied stocks, updating every intervening electric reading. Between 0 and 12 the apparatus needs three whole exchanges via 16 to compare against idle, returning the relay stock. Include every location. A separate bank records neighbouring occupancy. The second load makes the relative exchange sign measurable.

| Release on 16–12 then 0–16, repeated | Minimum through 13 | Through 37 | Through 131 | First below .94 |
|---|---:|---:|---:|---:|
| Field phase alone | .734193 | .000848 | .000016 | 6 |
| Registered v4 joint rotation | .947401 | .929766 | .759909 | 22 |
| Whole exchange then electric phase | .972478 | .972478 | .972478 | Never on this path |
| Electric phase then whole exchange | .984456 | .984456 | .984456 | Never on this path |
| Half the electric phase on each side | .984456 | .984456 | .984456 | Never on this path |
| An extra whole visit to 16–12 each cycle | .770151 | .005004 | .000016 | 6 |

The comparison reuses the old whole exchange once per eligible contact, with no angle to set. The quiet primary remains unchanged. The field-only control is the prescribed bridge phase, retaining both paths. The time windows and .94 reference are exploratory, selected with earlier experiments and reviews known. The chosen quantity is an **internal** sign. Using the earlier home-pair value as a threshold on it does not make the readings equivalent. The record includes count 14 and counts out to 314, where v4 first gives less than half on this reader.

## Why the return is exact

For a single lower, the summed electric squares divided by 108 at 0,16,12 are 0,1/12,2/12 up to a common exterior term. Whole exchanges permute the two alternatives. One layer after another the accumulated relative phase in twelfths of a radian is 0,−1,−3,−4,−3,−1,0. The odd-sign probability is cos²(phase/2). Thus its minimum over **all** counts is cos²(1/6). Reversing the birth sign gives the complementary probability. Copying the location at launch gives 1/2 forever. The ordinary partners are separated by the vacancy with probability one at counts 2 and 5 modulo 6. The minimum probability of a neighbouring odd pair is zero.

More generally take N holders on any tree and a repeated list of disjoint layers visiting each edge once per sweep. Each transposition joins distinct components of the forest built so far. Inductively it joins the two permutation cycles on those components. A sweep is therefore one N-cycle. At any fixed layer position over N sweeps a given label visits each address once, since the common prefix is itself a permutation. With one nonzero charge of fixed value, all other labels neutral and fixed exterior, the electric cost depends only on that address. Every alternative thus accrues the same total phase, and all labels and links return. This proves exact recovery at those appointments. It gives no universal lower bound between them. The tests check every edge order on the allowed tree shapes through six holders.

Two equal nonzero charges can violate the phase conclusion. On a four-site path with compensation at 0, visit 01,12,23 in order. For lowers initially at 0,1 or 0,2 the integrated prices over four sweeps are 54/12 and 48/12 in phase units. Fixed total charge alone does not suffice.

## Where the simplification fails

Each sweep only permutes locations. Two occupied sets can separate under the identical schedule. Arbitrary repeated sweeps do not create attraction, and changing the electric phase never changes a sharp address probability. On the first strict arm an exchange can change the field work by 1/2. Exact periodic recovery leaves the cost during a period unexplained. The whole-exchange rule and repeated schedule are supplied. This result establishes a joint coherence signal under motion and leaves localization, binding, work isolation and an independent reason for that schedule open.

From the research root run `python -B -m model.candidate_laws.reciprocal_seam_v4.research.release.study`.
