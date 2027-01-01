# One choice of clock changes the calibration test

**2a and 2b · Same direct preparations, different accessible comparisons.** Suppose the laboratory can choose one of the nine writers as its registered clock **before** the preparation. Keep one exterior receiver of opposite lane, the three straight gates, one trial per draw, the same source distribution irrespective of registration and the [same exterior access rules](README.md#why-four-questions-suffice). No phase of the preparation may be selected from a reading of that clock. Continue to allow grants and ordinary and mounted payments after preparation.

Under these conditions all twelve standard preparations and their mixtures admit an exact common probability model. This changes the conclusion of the [fixed-clock calculation](FIT.md) because an equality of mixtures can be tested and rejected. The model is classical. The broader test with every individual instruction still fails, for just **one** unobservable contrast.

[Two registrations suffice](TWO.md) on the twelve enrollments. We ran the two direct N comparisons in the native kernel and used them to predict J's agreement counts.

## What a single registration adds

Use the [direct books](../../../books.json.gz) and any of the eight direct grant choices. Let the signs of the U,V alternatives at A, B and C be $x_0,x_1$, $y_0,y_1$, $u,w$. Write $d_A=x_0x_1$, $d_B=y_0y_1$, $d_C=uw$. A split has sign $-1$.

The straight writer [instructions](../../../device.py) give these possibilities for the one sign that can affect the extra clock report. The first two columns select a writer for U or V. The third selects the writer whose relay pays the gate after its first issue.

| Pair | U writer | First V writer | Other V writer |
|---|---|---|---|
| A | $x_0$ | $x_1$ | $x_0d_A d_B d_C$ |
| B | $y_0$ | $y_1$ | $y_0d_C$ |
| C | $u$ | $w$ | $u d_A$ |

At preparation each writer issues once, either before receiving its own first payment or after. Its own credit reaches one either way. Earlier issues in the rest of this circuit do not depend on any other private order through this clock. Consequently the [first-door bound](../../../../../../../../../../../../../../../openRSI/measurement/clock/mark/ACCESS.md#why-only-the-first-payer-matters) still applies with the one extra sign from this table. Every branch of an experiment uses at most one side per pair and this sign.

## Can an exterior receiver actually get the sign?

Yes. The [replay](registration.py) deduces a finite continuation from the paid books and [payment rule](../../../../../../../../../../../../../../../service.c). This part is a proof using archives. The [four fixed choices](README.md) were run natively.

1. Choose the next reader **one hop beyond** the writer's corresponding U or V outlet on the route to J. The reader is opposite the writer's lane. Register the even one first. Both lanes propagate credit by the same maximum rule. Registration is passive. It changes no balance, payment or physical door order.
2. Use the selected outlets' first receipts as usual. For a U or first V writer on an already selected side, the next reader has the report on its first receipt. On an unselected side, forward from its partner station U or V to its outlet and thence to that reader.
3. For the other V writer, first forward from the gate to V. The gate has already received the late relay's issue during preparation. Forward V to its outlet and then to the reader, including on a previously selected route. Use this final receipt, the second on a previously selected route and the first otherwise.

To forward, grant one more unit than the number of payments through the intended door, then permit those payments in order, including any intervening doors. No other station issues during these permissions. The next door follows from the number of direct issues, independent of signs. The writer never issues again in this continuation. Its earlier zero or one is the only value that can reach the reader from that column. The check covers 64 instructions, eight direct choices and nine writer choices on each of three placements. The longest continuation costs eight actual payments. No agreement about elapsed intervals enters.

## The one missing comparison

Take products of signs as a basis for functions of the 64 instructions. The eight direct questions give 27 products including the constant, by choosing none or either side at each pair. Multiply any such product by one table entry and cancel repeated signs. The first two columns increase the count to 54. Including the third gives **63**. Every such product is measurable using one direct choice and at most one registration. Conversely, any function of a branch's four signs expands into these products. Summing over branches introduces no other dependence.

The omitted product is $d_A d_B$. The equal draws from the 32 instructions with matching split status on A and B and the 32 with opposite status agree on all these experiments. Individually, **every two different instructions** are perfectly distinguishable by some direct choice. An exact density model on all 64 instructions would require mutually orthogonal supports and give the two pools orthogonal supports too. This contradicts equality on the permitted comparisons.

The [earlier permission to report private comparisons](../../README.md) supplies this exact missing bit. On all 192 straight cases J can read the parity from the arriving directions. Forcing the reports late makes it constant. This is a change in what may be communicated. With that earlier permission the full instruction distribution becomes identifiable.

## Why the standard preparations now fit

A difference of distributions invisible with a selectable writer has to be a constant multiple of the omitted product. This vector is nonzero on **every** ticket. If both distributions omit even one common ticket, the multiple must be zero. All twelve [standard enrollments](../../../device.py) use only split numbers 1, 2, 5, 6 and 7. The same reasoning applies to any mixtures of them.

Thus the distribution on those 40 tickets is uniquely determined by the accessible comparisons across independently prepared trials. Use that probability vector as a diagonal density matrix. For each experiment use diagonal effects giving the conditional outcome probabilities for each instruction. Their trace rule reproduces every measured distribution and respects every mixture equality. This construction does not require reading the ticket on a single shot. It establishes consistency with a classical representation and supplies no evidence for a noncommuting field, a Born mechanism or a universal clock.

Run `python3 -IBS registration.py` here. The code verifies both archive hashes, reconstructs the reported credits, enumerates the products and checks the additional private report and its late control.
