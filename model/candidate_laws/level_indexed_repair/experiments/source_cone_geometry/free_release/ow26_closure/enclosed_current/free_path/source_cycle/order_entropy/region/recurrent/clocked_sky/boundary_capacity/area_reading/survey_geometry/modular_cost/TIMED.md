# What one return can tell observer 0 about the entropy at 33 and 7

**2a and 2b · OPH-15 and OW-26.** Observer 0 pays 33 and waits for the next payment back from 33. Keep the launches where 0 was itself answering 33. On the [continuing comparison](ROUNDS.md), the mean receipt count during that trip falls as the entropy rate at 33 and 7 rises. The issue count rises. A second change gives the **same entropy slope** but leaves even the joint signed segments of both endpoints on every kind of first return initiated at 0 unchanged in distribution. In the reverse direction, a single bit on the first question from 33 gets the entropy slope right on both changes.

[Exact replay](timed.py) · [54 uninterrupted banks](rounds.json.gz)

[A third change](PHASE.md) keeps even the joint list of returns initiated by all three leaves. The first door with six interval counts recovers every first variation of the supplied program frequencies.

## Two changes at fixed work

Use [the same six programs](ROUNDS.md#where-a-round-ends) on the same 54 openings. No new label enters after preparation. At a fixed opening pick programs independently across rounds. Start each cell of opening and program at probability $1/324$. In the table add the indicated amount at buyer 33 and subtract it at buyer 7. All other weights stay fixed. Thus conditional changes at each opening are 54 times as large. Use $|t|,|u|<1/324$.

| Opening | Program | Amount | Missing order bit $M$ at buyer 33 | At buyer 7 |
|---|---|---:|---:|---:|
| 0000 | Late | $t$ | 0 | 1 |
| 0222 | Early | $-t$ | 0 | 0 |
| 0000 | Early | $u$ | 0 | 1 |
| 1010 | Late | $-u$ | 0 | 0 |

The $t$ change is the original one. For $u$, the eight numbered paths at 1010 late are those at 0000 early with the first moved to the end, for either buyer. Indeed the initial grant at 0 pays 33 and collects, leaving 1010. Each program returns to its opening. Hence the final grant in the rotated order follows that same path. Both changes preserve all 87 pooled path counts with buyer retained, the directed work table, work volume $1/18$ and all four round periods.

The share of missed orders changes by $-t-u$. Write $S$ for the entropy rate of the two inside books in nats per round. By [counting exteriors](ROUNDS.md#the-ceiling-at-every-length),
$$
 \Delta S=(t+u)\ln2-D ,
$$
where $D$ is the relative entropy of the changed inside law from its reference per round, conditional on the opening and averaged over openings. In particular $dS=(dt+du)\ln2$ at the reference.

## A launch condition changes the timing test

Take every issue at 0 to a leaf. End at the first later receipt from that leaf. The launch reaches the leaf before the response, which can include other grants or receipts in between. Several launches can share one return. The reading specifies causal order, with no assumption of immediate reflection.

Pool one record per launch. At 0 retain all signed entries from the launch through the issue answering the return. At the leaf retain all signed entries from hearing the launch through sending the return. Match by directed contact ordinal. **All 366 such records have unchanged frequencies** on the entire square of changes. Absolute clock origins, round numbers and purchase cuts are omitted.

Now include whether the launch itself answered a receipt from that same leaf. For launches answering 33 with a payment to 33, count intervening issues $I$ at 0 strictly between launch and return and receipts $R$ after launch through the return. Only three counts change per round.

| $(I,R)$ | Change |
|---|---:|
| $(6,2)$ | $t/2$ |
| $(5,2)$ | $-t/6$ |
| $(6,3)$ | $-t/3$ |

These launches occur $1/9$ times per round on average throughout. Summed over them, $I$ rises by $t/6$ per round and $R$ falls by $t/3$. For a strict local clock assigning $a>0$ to an issue and $b>0$ to a receipt, the summed duration changes by
$$
 (a-2b)t/6 .
$$
Fixing the round period $9a+4b$ allows either sign or zero. The two individual clocks are measured. Their relative price in this duration is supplied.

The $u$ change alone preserves **all 564** pooled records even when including the full identity of the sender that triggered the launch, or the absence of a sender. No function of that single return record can price the entropy change over both variations. Retaining the launch's position in the nine-issue round changes this comparison.

## A single reverse question prices both changes

The [reverse clock comparison](REVERSE_CLOCK.md#ask-from-7-instead) keeps the first issue from leaf $v$ to 0 in each round. Call $W_v$ the number of **further receipts at 0** after receiving that question through issuing the first payment back to $v$, possibly in the next round. Observer 0 can do this alone. It marks the first receipt from $v$ in its own nine-issue round and counts until paying that leaf. The leaf can check the ticket correspondence. Its own receipt count during the trip is always one.

For each leaf the reference counts at waits $0,1,2$ are $798,852,294$ per 1,944 round pairs. The changes in probabilities are exact.

| Leaf | Wait 0 | Wait 1 | Wait 2 |
|---|---:|---:|---:|
| 7 | $-t-u/2$ | $t+u/2$ | 0 |
| 33 | $t$ | $(u-t)/2$ | $-(t+u)/2$ |
| 65 | 0 | 0 | 0 |

The original wait at 7 gives the entropy slope along $t$. Its entire three-value law is unchanged when $u=-2t$, even though the entropy slope there is nonzero. Instead retain just the **bit** $W_{33}=2$. With $p_2$ its probability,
$$
 \Delta S+2\ln2\,\Delta p_2=-D .
$$
Thus one binary reading suffices for the first variation on the whole two-parameter comparison. If the aim is to distinguish both transfers, keeping the three wait values at 33 gives $t$ and $u$ separately. A single event probability in this three-value law cannot determine both. Pooling every return initiated by a leaf, the four interval counts of the reverse clock comparison have fixed frequencies for each leaf. The first-question selection is essential here.

**Why the factor two?** At 0000, if 33 bought the round, its first payment reaches 0 before issue one or two. The reply needs at most one further receipt. Otherwise the first receipt from 33 precedes issue eight, and the ninth issue follows a receipt from 7. The reply to 33 is issue one of the next round. It takes the second further receipt exactly when that round is late, which still has probability $1/2$. At 1010 the wait for 33 is always one. At 0222 both changed programs give wait two, and the wait for 33 is settled within the round for every program there. This gives the last column for 33. For 7 at 0000 the wait is one exactly when the buyer is elsewhere. At 1010 the two changed programs differ in the same way only when the next round is late. At 0222 both changed programs give wait one. This gives the middle column for 7.

Observer 0 uses a measured round origin in this test. Dropping that information changes the required comparison.

## A longer reading with no round marks

On 0's uninterrupted signed stream count the following occurrences, normalized per round by the known issue or receipt totals. Allow overlapping windows.

* $U$ counts three consecutive receipts from 33, 65, 33 in order.
* $V$ counts occasions when 0 answers 33 by paying 7, and its eighth **subsequent** issue is directly funded.

Then
$$
 U=213/1944+t/3,\qquad V=1188/1944-u/2,\qquad
 \Delta S=\ln2\,(3\Delta U-2\Delta V)-D .
$$
The comparisons use just 0's own clocks with the sender and recipient retained. Single and adjacent receipt frequencies are fixed. Under $u$ alone the receipt senders cannot even distinguish the two signs of $u$ at arbitrary length after pooling openings. At 0000 and 1010 they are always the buyer followed by 65, 33, 7. Reversing $u$ exchanges the two laws of the buyer stream. This argument drops the preparation and opening label.

For consecutive issues retaining their recipient and any immediately preceding sender, length seven first distinguishes $t$ alone and length nine first distinguishes $u$ alone. This minimality concerns pooled word frequencies with no round index.

## Checks and the preparation

The reader constructs every consecutive pair of programs from the measured segments. Each leaf pays 0 at least once per round, so two rounds suffice for every return and every window above. For each opening and ordered pair of programs multiply their conditional probabilities and the opening weight $1/54$. Sum the occurrences starting in the first round only. This gives polynomials of degree at most two, checked coefficient by coefficient including the mixed term. The prepared trials establish the segments and their common closing doors. The probability statements assume the indicated independent draws.

For another comparison retain the preparation at 0 and the local round origin. Then **five** issues suffice for the [missed order test](ROUNDS.md#what-0-knows-before-its-last-issue) on the current round. The preparation gives 53 different signed hub books for the 54 openings. With four further issues three groups still disagree on $M$. With five, none do. The eight-issue test treats the current round alone.

There is a simple way to check $M$. When the buyer is outside the pair, $M=1$. Otherwise count the leaves that collect at their first contact before 0 first pays the buyer in its cycle. Call the number $k$. Let $d$ be the ordinal of the buyer's first payment to 0 among its first three issues. In a late round the buyer spends all three grants before first receiving if $k>0$. In an early round it spends zero for $k=0$, $d$ for $k=1$ and three for $k=2$. Each collection ends a path and a new grant reaching 0 must start the next. The other inside leaf has no grant. Hence the two inside books agree exactly for $k=2$ or $k=1,d=3$.

Run `python3 -IBS timed.py` here. The added test distinguishes clocks and choices of signal on this supplied family. Neither work volume nor a delivery date supplies a proper length or acceleration.
