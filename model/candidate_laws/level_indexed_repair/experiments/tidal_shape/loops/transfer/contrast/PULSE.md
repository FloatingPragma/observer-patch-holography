# Can a clock that agrees on payments predict the replies?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1477 · q97.** On 192 purchases, observer 149 and three neighbors can reproduce every outgoing interval by counting the same traffic. Over the full windows, if the offset ignores the sender's intake list and the counters have the form below, **no clock that advances at every intake close of 149 also agrees on the replies**. Allowing that list admits a clock advancing at every close on 62 purchases. Matching by whom 149 paid last removes the discrepancy on all 192. We can explain that success entirely by the order of payments. Proper time and the final law remain open.

[Predictions](RETURN_PLAN.md) · [Native runs](pulse_native.py) · [Replay](pulse.py) · [Integer proof](four_clock.py) · [Earlier experiment](LAUNCH.md)

## A detector that sees one extra unit

Use the [48 earlier preparations](PEER.md), ordinary priority and two units at 233[5]. Brackets count lifetime receipts. An intake is a maximal group of consecutive receipts in a signed book. At 149[20], supply $q$ units before service. The grant and the registrations are supplied apparatus. Compare each purchase separately after the bounded repair settles.

* With 21 and 22, the books at 149 agree through the first two issues after 149[39]. In both, 149 has one resident unit just before receipt 20. Receipts 20 through 39 add twenty. Before service at 39 it has paid thirteen triples to 112, 190, 186 since the grant. Keeping the resident unit leaves $q-19$ to pay. With 21 the last triple lacks its third issue. With 22 it is complete.
* **At 186[34] the payer is 145 with 21 and 149 with 22.** In the first case receipts 34 to 36 are one intake from 145, 149, 233. The payment from 149 follows 149[40]. In the second, 149 pays alone after 149[39]. All 48 pairs separate. The signed prefixes agree through 112[59], 186[33] and 190[34] and differ at the very next receipt at each home.
* On the [further test](RETURN_PLAN.md#a-two-way-test-on-a-further-purchase) with 23, the prefix at 149 agrees with 22 through its first issue to 112 after 149[40]. The extra issue goes to 190 before 149 receives again. The books at 190 agree through 34 and differ by 35. This passed on A with 46 and 71, the development preparation, and on all 47 others.

These are exact counts on related interventions. They give no sampling uncertainty for other openings. They leave the physical interpretation of delays open.

## Which clocks can agree on the outward trip?

Start at the first intake close at or after 149[22], 112[42], 186[18] and 190[17]. Each observer can give a separate fixed nonnegative weight to each of three incoming and three outgoing contacts, plus one weight for each intake close. Its counter adds the weights of its own entries. This allows different scales at every home. The weights on a purchase need not work on another purchase.

Match a [first service](LAUNCH.md#what-is-actually-recorded) from one close to another by the directed payment ordinal. Keep the issue position among the first three, the complete ordered list of payers at receipt and the ordered suffix after this payment. **Offset assumption.** On any two matches with the same direction and these same three attributes, the difference between receiving and sending readings is constant. Equivalently, the sending and receiving intervals agree. The two directions have separate offsets. We require no common origin, known offset or prescribed pulse spacing. The assumption could fail for an observer with variable handling or travel delays.

**Result.** Use only payments from 149 to 112, 186 and 190. The entire family of solutions on these books is as follows.

* At 149 count issues to 112, 186 and 190 with arbitrary respective prices $a,b,c \ge 0$.
* At each neighbor count only receipts from 149, at price $a+b+c$.
* All other weights are zero, including every intake weight.

Here is an integer check of necessity. Number the consecutive launch closes at 149 from zero. For each receiver take differences between matched stops of the same class. The [two tables of multipliers](four_clock.py) use the first ten launches. Use the first table if launches 0 and 7 reach 112 in the same class and the second otherwise. On each grant 40 purchases use the first and eight use the second. Each triple $(i,j,d)$ means multiply the interval equality from launch $i$ to $j$ by $d$ and sum.

1. Every launch reading cancels. The coefficients of the receiver's intake count and receipts from 149 are zero. The other five coefficients are strictly positive at **each** neighbor. Nonnegativity forces those fifteen weights to vanish.
2. On launches 1 to 2 at 112 and 190, and 4 to 9 at 190 and 186, each receiver has one intake and one receipt from 149 per launch step in the interval. Therefore at all three receivers the sum of those two remaining prices is the same number $t$.
3. For each forward comparison let $m$ count the receiver's receipts from 149. In the corresponding sender interval each door has paid exactly $m$ times. Let $I_s,I_u$ count intakes at 149 and at receiver $u$, and $N_h$ count receipts at 149 from $h$. Write $d$ for each home's intake price with the home as subscript, and $e_h$ for the price at 149 of receipts from $h$. Equality now reads

$$
m(a+b+c-t)+I_s d_{149}+(m-I_u)d_u+\sum_h N_h e_h=0.
$$

The eight columns for $a+b+c-t$, the four intake prices and the three incoming prices at 149 have rank eight on every purchase. The replay eliminates with integers. Conversely each sender interval contains $m$ issues to each door, so the stated family satisfies every forward equality. Counting intakes looks equally good on the short train used in step 1. The later records break that tie.

## A test on replies alone

Normalize $a+b+c=1$. At a neighboring sender count $n$ receipts from 149 between two launches of replies of the same class. At 149 count issues to each door between the corresponding receiving closes. Subtract $n$ from each of the three counts in the order 112, 186, 190. The resulting vector $v$ gives the discrepancy $v\cdot(a,b,c)$. No reply entered the outward proof.

**Every purchase contains $(1,0,0)$**, including the development case and the 47 further tests at grant 23 on which we predicted this vector. For example, on A with 12 and 25 and grant 22, observer 186 pays from closes 23 and 36. Observer 149 receives at 29 and 42. The first issues enter the same list 112, 186. The sender counts seven receipts from 149. Observer 149 counts eight, seven and seven issues respectively.

Here is the smallest possible worst absolute discrepancy with exact outward comparisons. The columns count purchases. One unit means a complete cycle of three issues at 149.

| Grant | 0 | 1/3 | 1/2 | 2/3 | Reply pairs | Pairs with the same last payee |
|---|---:|---:|---:|---:|---:|---:|
| 21 | 0 | 0 | 48 | 0 | 1,957 | 1,067 |
| 22 | 7 | 1 | 40 | 0 | 1,640 | 1,276 |
| 23 | 0 | 0 | 40 | 8 | 1,672 | 893 |
| 32 | 0 | 0 | 48 | 0 | 2,758 | 1,782 |

The bounds allow zero prices. Every nonzero vector has one sign with entries of magnitude one on one or two doors. Thus its absolute discrepancy is the sum of those doors' prices.

* If a door never appears, only the issue to 186 can carry a price in an exact fit here. In all seven cases 149 makes no such payment between 149[40] and 149[42]. This clock stalls.
* If only singleton sets cover all three doors, equal prices attain the lower bound of a third. If all three pairs occur, summing them counts each price twice. Equal prices attain two thirds.
* Otherwise a pair and a set containing the remaining door require at least half. Split the unit equally over two doors that never occur together to attain half.

This excludes a strictly advancing clock at 149 under these exact assumptions. It leaves variable offsets, clocks with memory and clocks with errors on the outward trip open. The numbers are bounds on interval disagreements, not measured physical delays.

## Which payment comparisons cause the disagreement?

The result above uses windows that extend beyond the run of complete triples at 149. In 1,714 of the 8,027 reply pairs, 149 pays once to each door between every two consecutive intake closes in the interval. **Every outward clock agrees on all 1,714.** The reverse payment count gives $n$ issues to the sender, so each other door also gets $n$ and the interval costs $n(a+b+c)$ on both sides. All 3,009 pairs with a nonzero discrepancy vector contain an incomplete cycle. Some incomplete cycles still agree.

### Let the offset also depend on who paid the sender

Retain the window, prices and receiver condition. Now compare two launches only when their senders have the same ordered intake list as well. This allows different offsets on more finely distinguished payments. The [second replay](scope.py) checks all 192 purchases separately.

| Grant | Comparable reply pairs | Wider outward family | Some original counter fits | Some clock advances at every close of 149 |
|---|---:|---:|---:|---:|
| 21 | 391 | 48 | 48 | 0 |
| 22 | 362 | 48 | 48 | 33 |
| 23 | 450 | 39 | 42 | 7 |
| 32 | 733 | 16 | 48 | 22 |

The last three columns count purchases out of 48. A wider family permits a positive weight outside the original six columns on outward payments alone. An original counter fits both directions when some door is absent from every discrepancy support. This happens on 186 purchases. On 42 the vectors are all zero. **On 62 purchases a clock from the full class agrees both ways and advances at every tested close at 149.** The other three observers need only have nonnegative weights. Even those 62 fits establish no elapsed unit.

Each line of the [proof table](scope.txt) is numbered from zero. A purchase gives two line numbers for the wider-family test and the advancing-clock test. A clock line gives nonzero integer weights in blocks for 149, 112, 186 and 190. Each block orders issues by increasing neighbor address, receipts the same way, then the intake price. A stall line gives signed multipliers on the interval equalities in replay order. Their weighted sum has nonnegative coefficients. Every positive coefficient forces that weight to zero. The sum covers either every column outside the original six or every contribution to one interval at 149. A clock line proves feasibility by substitution. The replay also checks that the original six columns alone still impose exactly the three price relations. A numerical search supplied the witnesses. The proof uses only integers.

## Why one more local reading works

**Reverse count identity.** At a first service from $u$ to $v$, observer $v$ can predict how many receipts from $v$ observer $u$ had recorded at launch, counting from the start of the purchase. Count the issues from $v$ to $u$ in the book of $v$ through the receiving close.

To prove this, use the [ordinary alternating service](../../../../../SPEC.md#opening-and-service) with complete deliveries and a common opening cut without a payment in flight. All earlier issues from $v$ to $u$ have reached $u$ by the launch close. Another such issue before the first service would give $u$ a later receipt before it issues. The two stations cannot send in the same half-service. From receipt of this payment through the end of that intake, $v$ makes no issue. Thus the two counts agree. This argument uses the order prescribed by the law. Neither observer reads the scheduler as a clock.

The replay checks this equality on **1,247,171** first-service matches across the 192 books, including other contacts outside the four observers. On the 7,152 selected replies to 149, counting only whole cycles loses one unit on 2,672. Count instead one per whole cycle plus one if the reply sender has already been paid in the unfinished cycle. The first payee and the cyclic order are readable from the issues. The last payee fixes the phase. This gives the sender's count exactly. Alternatively, only compare replies with the same last payee at 149. All 5,018 retained comparisons agree for every allocation of the unit.

The phase correction can also keep every reply. For equal prices the reading at 149 is its total issues divided by three. Subtract the difference between this reading and the number of issues to the respondent. This is a fixed offset for the contact and phase within each purchase. The difference has magnitude at most two thirds by cyclic service. All replies now agree. The correction recovers an exchange count. An independent clock still needs to predict a duration that this payment identity leaves free. An example would be a calibrated interval between returns when the number of payments to the respondent stays fixed.

## What happened to the earlier forecasts?

These use the [directed delays and list adjustments](LAUNCH.md#which-delay-comparisons-imply-the-agreement) on the full comparison network. That is a different assumption from fixed additive local readings on four homes. As in [the study at 69 and 96](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/COUNTING.md), reproducing one feasible assignment and being forced by every assignment are separate tests.

**A second way to compare the original launches.** Retain the timing omission on 112[37] to 81[51]. At the station receiving 32 units, replace the common funding adjustment by a separate price for each issue position plus a separate price for each destination. Apply both from the funded service onwards. Keep the adjustment at 233[5]. Repetition across services again forces $L=T$ on 48 purchases at 149 and 48 at 186. The [earlier obstruction](LAUNCH.md) concerns a private cost incurred only once on the first issue. Repetition removes that freedom under the new assumption.

**Later meeting at 81.** With 32 at 149, drop every timing equation launched at either funded close, and all on 112 to 81. The [forecast](RETURN_PLAN.md#forecast-from-one-case) specified the triple 54, 108, 112 and the first issues from 54 and 112, paid by 75 and 149 alone. The following counts include A with 46 and 71 in the first row.

| Eligible close at 81 | Sender closes in order | Registered mark for 112 | Purchases |
|---|---|---:|---:|
| 78 | 97, 59, 76 | 76 | 18 |
| 81 | 100, 62, 79 | 79 | 7 |
| No matching triple | — | — | 23 |

Take $T'$ from 54[55] to the new launch at 54, $L'$ from 112[22] to the new launch at 112 and $E$ from 54[55] to 54[63]. With the [prior forecast](PEER.md) $n$, all 25 eligible books force $T'=L'$. Only 18 force $8T'=(n+24)E$, against 14 for the constant $60E$. The seven shifted meetings instead give $8T'=(n+27)E$. This correction came after inspection. It agrees with the handoff counts on a feasible assignment. Dropping 54 to 81 as well still forces equality on 25, but leaves the corrected ratio open on peer with 12, 25 and 46. The [short wait rule](../../../../../openRSI/switch/transit/intake/dial/returns/peer/relay/contact/THIRD.md) forces neither original relation on any eligible purchase with either omission.

In the causal past of the new close at 81, retaining 54 to 81, both original predictions follow in 16 cases. Eight give equality alone and one gives the ratio alone. Using the correction leaves two exceptions. On A with 12 and 25 the ratio is free, and on A with 25 and 50 equality is free.

**The failed calibration.** Keep both routes to 81 omitted along with the funded launches. Starting at 112[42], test 43, 44, 49, 54 and 58 at successive offsets of 1, 2, 5, 8 and 10 payments from 149. Starting at 186[18], test 23, 24, 33 and 34 at offsets 3, 4, 9 and 10. The forecast for each span is its offset times $E/8$.

* On the original 32-unit purchases, all nine ratios follow on all 48. With 22 the same payment counts recur, yet only one individual ratio follows, the four-step interval at 186 on B with 44, 46 and 71. With 21 the five counts at 112 recur and none of their ratios follows. At 186 receipt 34 is inside an intake.
* Restore the routes to 81 and remove the timing from 149 to the reader under test instead. With 32 the five ratios at 112 and the first and last at 186 still follow in every case. None follows at the tested stops for 21 or 22. With 22 the two ten-step spans agree under the original omission. Removing timing from 149 to both readers instead leaves even that agreement open.

A free span can change slightly while the strict order is preserved. The replay verifies a strictly feasible assignment and tests implications by exact elimination. A failure to force $E/8$ establishes ambiguity, not a measured change in clock rate.

## Replay

Run **python -IBS pulse.py** here. The replay clears the signed books independently and checks every proof and coverage count. With the native dependencies run **python -IB pulse_native.py** to repeat both traversal orders for the new grants. The [earlier native replay](launch_native.py) covers the 32-unit purchases. SHA-256 values refer to the uncompressed JSON.

| Grants at 149 | Records | SHA-256 |
|---|---|---|
| 21 and 22 | [96 purchases](pulse.json.gz) | 518ad8b847cc583362e772d1b910a7bce748854c6c31a69a89f79da73bce9cee |
| 23 | [48 purchases](reply.json.gz) | e91b2e30fcfa965cc4f76c57c09ce9227469407f55a429b0b4621bc683198e90 |
| 32 and controls | [Earlier archive](upstream.json.gz) | 67e862ddb40bc99f57cdc119aa7f0f4a85301469e80190901c0163426cdbce62 |
