# Can 52 use news from 33 to compare two intervals?

**2a and 2b · OPH-09, OW-26 and OW-27.** At receipt 36 observer 52 has heard that 33 reached credit 50. What will the next receipt say? On two launches the answer follows from **who paid 52 one receipt earlier**. If it was 79, expect 51. If it was 33, expect 53. This difference supplies a test of [the timing comparison at 52](BALANCE.md) with receipts at every endpoint.

On a third launch the last report is always 51. The first report varies. To represent the **change** in reports by a ratio of elapsed intervals, one timing rule using only ordinary local histories must miss by at least $1/4$ somewhere in the panel. A rule that reads one additional bit at the first receipt fits exactly. These are tests of a proposed way to read intervals. The reports themselves count receipts.

[Registered reports](receipts.json.gz) · [Exact replay](receipts.py) · [Native repeat](receipts_native.py) · [Signed paths](RADAR.md)

## What 52 receives

Use level-indexed repair v0.1, bounded Level 202, seed 1477. The final law has not been found. Take the [settled openings](RADAR.md#a-prediction-from-exterior-readings) A, B and the routed replacement C. On fresh copies fund 81, 33 or 52 with one unit before the alternating grants at 7 and 20. Use both service orders. Each receiving observer advances its own credit.

Register 52 with 33. Write $M_i$ for the latest credit of 33 carried to 52 on receipt $i$. Keep receipts 33 to 34 at 52 as the reference. Their reports are 46 and 48 on all nine copies. The target runs from the first return from 35 after 52 pays it during the probe to the next receipt at 52, from 33. Compare the advances in the two intervals by
$$
 r=\frac{M_{i+1}-M_i}{M_{34}-M_{33}} .
$$

| Launcher | Opening | Target credits at 52 | Reports of 33 | $r$ |
|---|---|---|---|---|
| 81 | A, B, C | 36 to 37 | 50 to 51 | $1/2$ |
| 33 | A, B, C | 36 to 37 | 50 to 53 | $3/2$ |
| 52 | A, C | 35 to 36 | 49 to 51 | $1$ |
| 52 | B | 35 to 36 | 50 to 51 | $1/2$ |

On the first two rows 52 receives from 35, issues to 33 and receives from 33. On the launch from 81 the payment comes straight back. On the launch from 33 the path after 52 issues is
$33\to16\to29\to16\to33\to54\to33\to52$.
The sender at 52's credit 35 separates these cases before the target starts. This is a retrospective prediction on these preparations.

Registering 52 with 7 instead gives 96 at **both** target endpoints in those rows. On copies registering 33 with 16, observer 33 hears 82 at its credit 51 and 84 at 53. The replay matches directed tickets by ordinal and reconstructs each report from the earlier tickets and local book order. The native check compares the ordinary payments across registrations. Each registration uses a separate copy.

## A timing test with only receipt endpoints

Use A or C and the two launches $u=81,33$. Write $U_u$ for the proposed duration of 52's target and $R$ for the common duration of its earlier reference. At 16 write $X_u$ for the duration from credit 82 to 83 and $D_X$ for the next gap to 84. All these endpoints are receipts. B has reached 82 at 16 before launch.

Use the [additive account](BALANCE.md#a-finite-implication-with-no-bound-on-the-length-of-the-ordinary-history). Each directed ticket, identified by its two ends and ordinal, has a positive duration repeated across launches. Each wait from receipt to issue is a nonnegative function of the turn and the full earlier local signed word, including local funding of this grant. Use the same comparison units for those prices. Include the reference in the common opening. It uses ticket 11 from 52 to 33 and ticket 16 back, with the two local waits. No other opening interval needs a price.

From 16's credit 82 to 52's credit 36 both grants follow $16\to7\to18\to35\to52$. The four tickets and all four waiting histories agree. Call the duration $g$. The two bills for $D_X$ agree too. With 81 paying, 52 reaches 37 before 16 reaches 83. With 33 paying, 52 reaches 37 after 16 reaches 84. Hence
$$
 g+U_{81}<X_{81},\qquad g+U_{33}>X_{33}+D_X .
$$
If 16's ratio $X_u/D_X$ transfers between launches, then
$$
 U_{33}-U_{81}>D_X>0,\qquad U_{33}/R>U_{81}/R .
$$
The replay checks the subtraction by counting every ticket and turn. After removing $D_X$ from $X_{81}-X_{33}+U_{33}-U_{81}$, ten flights and ten waits remain. The sign needs only the repeated spans and the displayed orders. No clock origin enters.

Receipt counts give one for both ratios at 16 and one for both at 52. They fail this joint test. The carried ratios at 52 have the required ordering. To use them as exact duration ratios would also require $R>D_X$ in the proposed units.

## A sharp error bound for one rule across openings

Keep one price rule across **all three openings** and launches. Let it read the ordinary histories specified above, with no foreign reports or external opening label. Score it by the largest absolute difference between $U_u/R$ and $r$ in the table, where $U_{52}$ uses credits 35 to 36.

On the launch from 52 the target follows $52\to33\to52$. Both its tickets and the two full local waiting histories agree across A, B and C. The same holds separately for the reference. Any such rule therefore gives one ratio $v$ against two readings, so
$$
 \max\{|v-1|,|v-1/2|\}\ge1/4 .
$$
The complete reports at 52 from separate registrations with 7, 35 or 79 also agree across these copies. So do the reports at 33 from 16 or 52. With 33 registered at 52 the only difference in the entire report sequence is at credit 35. The bound concerns the interval comparison. There is no difficulty forecasting the final mark 51 on this launch.

## Explicit timing controls

Give every flight and wait cost one except for the following waits. Write a turn as incoming neighbour, reader, outgoing neighbour.

| Turn | Cost | Turn | Cost |
|---|---:|---|---:|
| 35, 18, 35 | 13 | 52, 33, 16 | 13 |
| 52, 79, 110 | 25 | 56, 83, 114 | 201 |
| 16, 29, 16 | 57 | 56, 83, 110 | 193 |

At 52 encode issues to 79, 35, 33 as 0, 1, 2 and receipts from 33, 35, 79 as 3, 4, 5. Read the signed entries **before** the incoming receipt, omitting funding marks.

* On $35\to52\to33$ charge 77 after suffix 4051. Otherwise charge $117-s$ after two issues and 37 in the remaining cases.
* On $33\to52\to79$ after suffix 0142 charge $1+s$.

The first and second adjustments involving $s$ occur at 52's receipts 35 and 36 on its own launch. The second wait starts at the end of the target. The resulting prices are
$$
 R=80,\qquad U_{81}=40,\qquad U_{33}=120,\qquad U_{52}=120-s .
$$
On A and C both consecutive gaps in [the comparison at 16](TURNS.md) cost 60 on its two launches. Both gaps at 83 cost 200 on its two launches.

**Four entries.** Take $s=0$. This fits the first two rows. With fixed prices per directed link and waits reading only the turn and three previous signed entries, the reference and the 81 target have identical bills on A and C. Both would have ratio one. Four entries suffice to distinguish them. This memory comparison excludes ticket ordinals and funding markers.

**Best ordinary fit.** Take $s=60$. The ratio on the 52 launch becomes $3/4$ throughout. This attains the lower bound while preserving the other two rows.

**One delivered bit.** At the first adjusted turn read whether the incoming report is 49 or 50. Use $s=40$ for 49 and $s=80$ for 50. Retain that bit for the second adjusted turn. The first turn has no access to the later report. The fit uses the starting mark in the scored difference and was constructed from this panel. It establishes compatibility with a local timing rule.

## What the other intervals test

Within each grant take every issue followed by a next receipt at its issuer. Group by issuer and its entire ordinary signed word through that receipt. The [298 intervals in 59 groups](TURNS.md#how-much-local-memory-restores-equal-ratios) include C as a repeated control. Each of the three rules gives equal costs within every group. Flipping the bit changes none of those intervals. Exactly 280 contain neither adjusted wait and 18 contain both, so the two changes cancel. The receipt interval at 52 includes the first alone.

These agreements leave the split between handling and travel open. An independent clock comparison on 52's receipts could distinguish the proposed ratios from other conversions. Neither elapsed proper time nor a gravitational cause follows from the carried counts.

Run `python3 -IBS receipts.py` here for the archived checks. With the native dependencies, `python -IB receipts_native.py` repeats the registrations and checks the decompressed archive.
