# How far does one clock comparison travel?

**2b · OW-27 and OW-26 · bounded Level 202 opening 1486.** Compare the [common opening](LOCAL_BILL.md) of 29 exposures with an [archived purchase](crossed.json.gz) paying 520 each to 8 and 23. The first 14 reports give a repeating comparison of eight local clocks. It predicts 37 further reports on the longer purchase. **Four handoffs near clearance break the fitted comparison.** These are ordered reports carrying a receipt number. Identifying a freely propagating light signal, calibrating elapsed times and predicting a bearing require additional evidence.

[Opening records](bill_fork.json.gz) · [Reader](bill_pulses.py) · [Independent clock test](TEN_TURNS.md) · [What order alone allows](CROSS_DATES.md)

## Follow one report

Write u[i] for station u's ith receipt since first clearance. Start at 19[2] and follow the next issue to each successive station on each path. Match by payer, payee and ordinal on that directed route. At the destination take the first receipt with the specified report. The paths share their first and last links.

| Path | Arrival sequence | Local receipts between arrival and departure, ordinary priority | Reversed priority |
|---|---|---|---|
| Through 3 | 19 → 8 → 3 → 10 → 23 → 40 | 0, 0, 2, 2, 1 | 0, 0, 1, 1, 0 |
| Through 21 | 19 → 8 → 21 → 38 → 23 → 40 | 0, 0, 2, 2, 0 | 0, 0, 1, 1, 1 |

On both paths the latest reachable report from 19 at each send and intake is the same. Starting at **19[2+6k]**, 40 reads **121+2+6k at receipt 7+6k**. Between reports the six stations on either route count **6, 8, 9, 9, 8, 6** receipts respectively. The issue positions after the last local intakes repeat too. Check $k=0,\ldots,13$ before the funding choice. With the pattern fixed, check $k=0,\ldots,50$ on the longer book, ending at 40[307]. The longer archive already existed. The transfer tests a pattern, with no independent replicate implied.

## A sharp timing test

Try a repeating assignment of dates to each station's receipts, with one period per report. Allow separate origins and arbitrary phase patterns, repeating after n receipts with n as in the path table. In units of that period bound every gap between $(1-\epsilon)/n$ and $(1+\epsilon)/n$. These dates compare local readings. No scheduler step supplies a duration.

At ordinary intake priority the signed transfers imply
$3[8]<8[5]<8[7]<3[9]$. At reversed priority replace 3[8] and 3[9] with 21[7] and 21[8]. Two gaps fit inside one, so
$$
(1+\epsilon)/9>2(1-\epsilon)/8,\qquad \epsilon>5/13 .
$$

The infimum is exact even with **uniform gaps at both endpoints** and a single table across priorities. For each issue following receipt i at station u, require u[i] strictly earlier than the corresponding intake. This and local order suffice. Insert issues in their local order using a sufficiently small positive step after that receipt. Place any leading issues early enough. No minimum flight time is imposed. On the shared opening the reader checks all 977 such constraints per priority. Table STRICT uses period 360 and deviation 2/5. Table WEAK uses period 936 and deviation 5/13 allowing ties across stations. Normalize each to period one and take a convex combination with any positive weight on STRICT to approach the bound.

## Where the comparison fails

Test all 3,322 constraints on the longer book at each priority. The strict table fails exactly on the following four. Each receiving posting already has 40[310] in its past. Thus the table respects every constraint in the past of the last predicted reception at 40[307].

| Payer's preceding receipt | Intake |
|---|---|
| 21[467] | 38[467] |
| 23[415] | 10[467] |
| 8[414] | 3[467] |
| 8[416] | 3[468] |

**Ordinary priority.** Even a new fit fails. The order $3[8]<8[5]<8[414]<3[467]$ encloses 51 periods plus one gap inside exactly 51 periods.

**Reversed priority.** A new fit is possible. The last 21 to 38 constraint above implies the date inequality $21[8]<38[8]$ after removing 51 periods. Together with the other signed orders this gives

$$
23[6]<38[6]<38[7]<21[6]<21[7]<8[5]<8[7]<21[8]<38[8]<23[7].
$$

Hence $(1+\epsilon)/8>(1-\epsilon)(2/9+2/8)$, or $\epsilon>25/43$. Tables REVERSED and LIMIT certify strict feasibility at 7/11 and weak feasibility at 25/43. Interpolation proves sharpness as before. The refit uses the final records.

## A control with different funding

Use the [two middle cases](../../../openwave/anchor_test/full_opening/exits/rhythm/nineteen/README.md), $(4,476,1,559)$ and $(6,854,1,179)$. Compare untouched copies with four extra units to 19 after receipt one, or one extra after issue one. In the original books 3[3] precedes 8[3]. With four extra their order reverses. Even these two dates cannot be kept fixed.

In the [native prefixes](../../../openwave/anchor_test/full_opening/exits/rhythm/nineteen/prefixes.json.gz) and the originals, the first return issue from 19 reaches 8 by its fourth receipt on all three schedules. Thus 19[1] precedes 8[4], even if the archive stops before that fourth intake. By clearance 10 pays 3 at least 158 times. With at least four initial grants 3 therefore pays 8 at least 54 times. Observer 8 has one grant, so its 55th issue requires 54 receipts. That issue gives 19 its 19th receipt. Thus

$$
19[1]<8[4]<8[52]<19[19].
$$

The late comparison on the active copies follows by balance and replay beyond the archived prefix. Even with fresh phases, six periods at 8 must fit inside three at 19. This excludes transferring the common period to those settings. Local service can explain the changes. Run **python3 -IBS bill_pulses.py**.
