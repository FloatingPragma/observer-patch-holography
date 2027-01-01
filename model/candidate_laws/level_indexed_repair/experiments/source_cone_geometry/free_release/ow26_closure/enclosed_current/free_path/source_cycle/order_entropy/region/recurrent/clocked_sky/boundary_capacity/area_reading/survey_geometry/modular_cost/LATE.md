# Two late returns price the missing openings

**2a and 2b · [Nested forks](FORKS.md).** Observer 2 can recover the mixture weights from its reply frequencies without identifying either leaf below 33. Count pairs of late replies five and ten launches apart. One bit about replies and the next spend also identifies the six preceding doors from **41** earlier launches. This comparison follows the OpenRSI team's question about timing at 25.

[Reader](late.py) · [Signed books](forks.json.gz) · [Order of clearance](CLEAR.md)

[Seven contact readings](SECTIONS.md) test the weights at fixed volume. [A single larger release](WINDOW.md) realizes the equal weights for 79 successive intervals at 2.

## The two frequencies

Use the [10,800 units at 12](FORKS.md#what-the-two-observers-count). At 2 a launch goes to 7. Mark one if 2 pays the collector X and then receives from 7 before the next launch. Otherwise mark zero. Write $C_j$ for the frequency of two ones $j$ launches apart, counting every starting launch. There is no restriction on the intervening bits.

| Lag of 38 behind 96 at 33 | Late per 120 | Pairs five apart | Pairs ten apart |
|---|---:|---:|---:|
| 0 | 5 | 1 | 0 |
| 1 | 5 | 0 | 0 |
| 2 | 5 | 0 | 1 |

Read cyclically, or continue into the next period. For an entry-invariant distribution on the 360 lists each cycle has equal weights within it. The cycle probabilities in lag order are therefore
$$
 w_0=120C_5,\qquad w_2=120C_{10},\qquad w_1=1-w_0-w_2 .
$$
Thus 2 can give 33 the two joint reply frequencies $w_0/3,w_1/3$ of [the lower comparison](FORKS.md#the-missing-comparison-at-33). The entropy deficit from the uniform census is $\ln3-H(w)$ nats. Two real frequencies are minimal for general mixtures because one linear statistic cannot distinguish all points of a probability triangle. One release visits one cycle.

## What 2 hears on a continued drive

Between consecutive launches write P and R for receipts from 25 and 7, S and X for issues to 25 and the collector. In a tie the two receipts arrive before either is spent. The table gives their actual order for each priority.

| Issues from 7 up to and including its reply | 7 first | 25 first |
|---|---|---|
| No reply | PXPSP | PXPSP |
| 1 or 3 | RXPSP | RXPSP |
| 5 | RPXSP | PRXSP |
| 7 or 9 | PXRSP | PXRSP |
| 11 | PXRPS | PXPRS |

The full table holds whenever **two further launches** occur. The late bit only needs one. By [clearance](FORKS.md#why-the-longer-trips-still-clear) each trip ends before the next launch. A returning launch cannot immediately follow a reply since 7 would next pay X. Put the launch visit at 0. As in [CLEAR](CLEAR.md#when-does-2-spend-again), 25 pays 2 last at visit $-1$. To check this here, a reply at $-1$ or $-3$ is impossible. In the latter case an intervening launch at $-2$ would have to be followed by another at 0, requiring two issues on each visit, but 2 receives only from 25 at $-1$. Thus 2 launches on its single issue. If 25 paid 2 then 12 at $-1$, it needed a payment from 2 at $-2$, requiring 25 to have paid 2 at $-3$, too soon to repeat that door.

Here is why 12 supplies 25 for the required visits. With two further launches, 2 must issue X, S, launch, X, S, launch. The intervening trip goes straight to X since 7 has just paid 2. Thus there are five P receipts besides the one R. Starting just after paying 2, worker 25 must make 15 issues to fund them. At most two receipts can be S, so 12 must pay 25 at least 13 times. If 12 misses any of its first six opportunities it has no surplus left on that visit, since a full turn includes a payment to 25. It paid at most five times before the miss. The first 15 issues of 25 pay 12 at most five more times, still too few even if 12 forwards them all. Hence 12 pays at visits 0, 2, 4, 6, 8 and 10. For just one further launch the corresponding bounds are two P receipts, six issues of 25 and five required payments from 12. A miss within the first three opportunities allows at most two earlier payments and two later, so at least visits 0, 2 and 4 are guaranteed.

The next P arrives at 5. Until then the one possible R can only pay X. If R is earlier or simultaneous, P funds S, with the next P funding the following launch. For longer returns, 2 pays X at 6. This already settles the late bit. With two further launches we can also settle the remaining order. Without help from S the next P would arrive at 11. An R at 7 or 9 funds S before that P. This can advance the next P to 9 after the earlier S, without changing the recorded order. An R at 11 shares an intake with P and the two issues S and the next launch follow together. The indices only prove order. Every launch ends its issue visit, starting with the first launch which can be funded only by 25. Indeed after any nonreturning trip only the three single P receipts fund X, S and the next launch. This proves the table by induction.

The last character S alone therefore also has frequency $w_0/120$. For the second frequency take the three characters at the end of each of two intervals ten apart. An R in the last three means late. Immediately before a launch the last 63 entries contain both triples, including the ten intervening launch marks. This width is sharp even using all signed records of that width. At either priority, phases 1 and 2 have identical histograms of all 62-entry suffixes at launch, hence also of any ten complete intervals. The replay verifies this by counting every cyclic suffix once per ending position. Eleven late bits already suffice for both frequencies.

## How many earlier launches identify the doors?

Read strictly before a launch. In each cycle start at any one legal list and follow its 120 trips. For each earlier trip use the table above. Group the 360 lists by the suffix read at 2. Every group is a singleton at the listed threshold.

| Reading at 2 | Threshold | Distinct suffixes at one fewer |
|---|---:|---:|
| Late bit | 87 launches | 358 |
| No reply, reply before X, reply after X | 50 launches | 359 |
| Reply and exactly one receipt before X | 41 launches | 358 |
| Whole signed intervals | 41 launches | 358 |
| Individual signed entries including previous launch marks | 243 entries | 358 |

The last two counts hold separately under either priority. Even with only numbered receipt slots and the choice of priority withheld, all **720** combinations of priority and list have distinct 243-entry suffixes.

## A single bit that keeps all the distinguishing power

At 2 mark a launch if **both** of the following are true before the next launch.

1. There is a receipt from 7.
2. Exactly one receipt precedes the issue to X.

A reply at visit 5 shares the first two receipts with P. Earlier replies precede P and later replies follow X. Thus this bit marks exactly the replies of lengths 1, 3, 7, 9 or 11. The first P still arrives at 5 for every returning launch with one further launch, so even the penultimate comparison works. The order of the two receipts in a tie does not matter.

The **same 41-bit dictionary** works at both priorities. At 40 there are only 358 different keys even with the complete signed intervals in the continued experiment. No other one-bit function of each of those intervals can recover all 360 lists with fewer consecutive launches on this domain. The 50-launch reading above drops the difference between a receipt alone and two together before X. That is why a single better chosen question can do more.

The [independent comparison at 25](../../../../../../../../../../../../../../../openRSI/community/forks/UPSTREAM.md) uses 45 counts or 51 parity bits on a different clock. Its forecast is made farther upstream. The windows at the two observers need no common duration, and the local forecasts do not assume delivery to each other.

## Compare both ends of one payment

Use the issue S from 2 to 25 immediately before the intervening launch, and its receipt at 25. For a target launch $j$ take the S before launch $j-1$. Both forecasts leave an additional launch in between. The first payment to 25 precedes the first launch in each of these banks. Between launches there is exactly one S.

At S, 2 already knows the marks of the trip it is finishing. Any R precedes S, including when R and P arrive together at visit 11. This follows from the table with two further launches. Take the 41 bits through this issue or the 50 three-way answers and decode the list for $j-1$. At the other end of S, 25 closes its window and can use [45 counts or 51 parity bits](../../../../../../../../../../../../../../../openRSI/community/forks/UPSTREAM.md) to decode the same list. Both advance the route once for the forecast at $j$.

For every target from 67 through the last, the S receipt at 25 precedes the issue matched to 2's last credit from 25 before $j$. Thus both records precede the forecast event by ticket order. The reader verifies the order and identical predictions on **4,308 launches**. Moving to the next S receipt at 25 loses this chain ten times. No forecast message is assumed to have been sent.

What if only the route at $j$ matters? Exactly **40** of the chosen bits at 2, or **44** of the counts at 25, suffice at this earlier comparison. The reader groups suffixes by the route after one intervening launch and checks both failures with one fewer. For instance the lists 122011 and 122121 before that intervening launch have the same last 40 bits at 2. The intervening routes have lengths seven and five. The target is the same single exit to X. The following routes again differ, at lengths eight and six. Recovering the entire list thus buys a distinct later prediction.

## The boundary of the claim

The reader checks all 4,828 intervals with a following launch on the eight archived banks, including the five-character words. The first 120 launches are omitted from the list test. On the remaining 3,876 launches each decoder predicts the preceding six numbered issues traced independently from the six books. This includes the final launch as a prediction target. Its own reply is never needed. The 41-launch and 243-entry comparisons were developed using these records.

For a different supply, even having one further launch need not preserve the full signed table. On [four further native banks](supply.json.gz) using seed 2, compare 789 and 792 extra units at 12. Both give 45 launches. Launch 44 has the same eleven-issue return, with **PXRSP** and **PXRPS** respectively when 7 has priority. When 25 has priority the words are **PXRSP** and **PXPRS**. Both mark late. Only the larger deposit gives the second pair of receipts before S. All six inside books and the prefix at 2 through launch 44 agree between deposits at each priority. The single bit stays one in every case. Launch 44 is a control of the interval formula, before the preparation cut used for the 3,876 predictions.

Run `python3 -IBS late.py` with the files from FORKS. In the native environment add `--acquire` to regenerate all twelve banks in both traversals.
