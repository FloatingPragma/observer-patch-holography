# What can observer 11 buy with one unit?

On bounded Level 202 opening 1499, four grants clear, leaving one resident unit at every working home. Observer 11 then receives one new unit and pays its next door. In three preparations 22 records the payment immediately. In the fourth, 24 receives it. To pay 22, observer 11 must spend three units, one at a time. Its own earlier issues predict which sequence occurs. Both payer and recipients recorded the tickets. [One-unit forecast and controls](PLAN.md) · [Paired readings](one_unit.json)

The four settings always fund 0 and 2. The other two grants go to 4 or 13, and 6 or 1. Setting 0 moves neither, 4 moves the first grant, 8 moves the second, and 12 moves both. Each trial starts from the same settled opening for its seed. The three seeds use bounded patches and the same rule. [Four-source preparation](../README.md)

| Opening | Units 11 spends to reach 22 in settings 0, 4, 8, 12 | Price on the source-free opening |
|---|---|---:|
| 1499 | 1, 1, 3, 1 | 1 |
| 1500 | 1, 1, 1, 1 | 2 |
| 1501 | 3, 3, 3, 3 | 1 |

Observer 11 pays its doors in the repeating order 22, 24, 2. On 1499 its opening door is 22. The four source preparations make it pay 6, 6, 4 and 6 times before the one-unit test. Four prior payments leave 24 ready. In that arm, 24, then 2, then 22 each receive a unit. This predicts the price from the source-only journal before the new unit arrives. The one-unit instrument and target were selected after the following two-gate experiment.

## Paying for a task with receipts held at two homes

Observers 10 and 11 defer service and retain what arrives. In the early mount they begin waiting before the four grants. In the delayed mount they begin after those grants clear with ordinary service. Observer 0 then either receives 32 units to send a question or receives none. Both gates next spend the entire retained balance, while recipients defer onward service. Each payment **to 23 from 10** or **to 22 from 11** completes one named task. Three direct calibration units at each gate completed one such task apiece on every opening. The assay supplies the meaning and unit cost of a task. [Paid journals](books.json.gz) · [All gates, payees and mixtures](readings.json)

| Preparation | What the named observer counted | Setting 0 | 4 | 8 | 12 |
|---|---|---:|---:|---:|---:|
| 1499 delayed, 32-unit question | Units held at 11 | 5 | 5 | 5 | 5 |
| Same trials | Payments from 11 received at 22 | 2 | 2 | 1 | 2 |
| 1500 early, 32-unit question | Units held at 10 | 17 | 16 | 16 | 16 |
| Same trials | Payments from 10 received at 23 | 6 | 6 | 6 | 6 |
| 1500 delayed, 32-unit question | Tasks at (23, 22) | (5, 1) | (5, 1) | (4, 2) | (4, 2) |

With the delayed mount and a blank question, every task count is zero. With an early mount and a blank, all three openings complete tasks from the original source receipts. Only 1500 distinguishes a source move by the retained balances, and its named task counts are (1, 1) throughout. Repeating the funded comparison with all marks muted reproduced every mechanical entry on both mount timings at 1501 and on the two positive correlation comparisons above.

Let each source move have probability one-half and let their probability of agreement be *t*, ranging from 0 to 1 inclusive. Give settings 0 and 12 weight *t*/2 apiece, and 4 and 8 weight (1 − *t*)/2 apiece. On 1499 the mean one-unit assay price is 2 − *t*. In the separate 32-unit delayed assay, 22 receives (3 + *t*)/2 tasks on average. On 1500 the early gate at 10 receives 16 + *t*/2 units on average. These are exact expectations for preparations reset to the same opening. The laboratory chooses the mixture. Keeping receipts and door positions across two exposures gives different readings. [Continued-exposure control](theory/README.md)

**What can 11 infer about the source?** On opening 1499, its first payment to 24 singles out setting 8. Let *p* be the frequency of that payment on repetitions drawn from a fixed mixture. Write *a* and *b* for the fractions with the first and second switches on. In the mixture, *b − a* equals the weight of setting 8 minus the weight of setting 4. The fraction of preparations with agreeing switches is therefore *1 − 2p + b − a*. Equal switch marginals suffice, even away from one-half. With just 11’s new payment and no marginal calibration, the sharp range is **0 to 1 − p**. Put all other trials in setting 4 or all in setting 0 to attain the two ends with identical new payments. For example, one payment to 24 in four can correspond to agreement on zero or three of those four preparations. On 1500 and 1501 all four settings make the same first payment within each opening, so this reader allows the full range from zero to one. These bounds concern mixture fractions or ideal probabilities. Estimation from a random finite sample adds sampling uncertainty. [Local payment sequences](one_unit.json)

**2a · Source and work on the same preparation.** In every one of the 24 marked shots, 4 and 6 counted their own earlier grant correctly upon receiving 0’s question. Both answers reached 0 before the tasks on 23 shots, including every delayed mount. On 1499 delayed, the second answer arrived on 0’s local query entries 90, 29, 102 and 29. On 1500 early, setting 0, the answer from 4 failed to return. The held apparatus produced 108–114 entries at 0, so its registered 160-entry stop was unreachable in every shot. The archived free-forwarding query uses another service preparation. [Original question and stop](../README.md)

**2b · Scope of agreement.** The source marks reach 0 through paired tickets. The later task payments appear in the issuing gate’s journal and the payee’s journal. Each ticket carries its door ordinal, local entry and receipt credit at each end. The comparison joins these records after the preparation. To close a gravity premise one still needs the physical-source calibration and an implication to a corresponding range, bearing, area or free-motion reading on the same preparation.

From this folder, run `python3 verify.py` and `python3 one_unit.py --read-only` for the cold journal checks. Run `python3 measure.py` and `python3 one_unit.py` to reproduce the archives from native service.

Two follow-ups separate the price of a named destination from transferable work. At 11 the [three prices](price_panel/README.md) change order after source clearance, while their minimum stays fixed. At 10, three recipients [complete eight tasks apiece](all_doors/README.md) for seven or eight additional grants, depending on the source placement.
