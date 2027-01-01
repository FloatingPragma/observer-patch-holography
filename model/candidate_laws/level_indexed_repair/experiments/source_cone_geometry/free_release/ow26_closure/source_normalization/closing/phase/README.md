# Closing the receipt phases outside the source

**2a and 2b · OW-26 · bounded Level 202.** Observer 2 has received 135 payments on the source arm and 129 on the blank. Both counts are at the same position on a three-receipt dial. This time **every home agrees modulo three** across the comparison. The paid source still saves three exterior grants with every next job price and payee matched. The two budgets now give different payment totals. The difference of six is the smallest possible on the tested aperture.

[Original comparison and source preparation](../README.md) · [Grant prescription and parity check](order.json) · [Signed books and peer reports](books.json.gz) · [Reader and acquisition](compare.py)

## Two predictions after the purchase

Use the same donor 2 and three occupied neighbours versus the primed blank. Supply **402 grants on the source and 405 on the blank**, only at contact depths six and seven, as a single budget per arm. The source makes 20,654 payments after formation and the blank makes 20,648. Both traversal orders agree on collars 14 and 18, without payments to collectors.

At clearance, pay for one new grant at 2, or separately at 25. We predicted equal ordered payment paths between the arms for each caller and equal receipt phases at both ends of each matching payment. Both tests pass. From 2 there are 100 payments on either arm. From 25 there are 99. All four releases end at the home ending 576134. The reader uses the issue sequences and matched receipts. A single surplus has at most one payer at each step. Each observer advances its own receipt count on the same local entries, preserving the initial phase agreement.

The [earlier 197 and 200 grant purchases](../README.md#where-the-clocks-still-differ) gave equal payment totals but 28 different exterior phases. Their further 45 payments agreed at both ends in only 34 cases.

## What the earlier records can still tell the observers

There are 77 differences in absolute receipt counts here. The paired monitors at 0 and 7 compare the last report before the fresh release with the reports that arrive during it. Both new callers give this same table.

| Receiver | Arm | Own credit at clearance | Last report of the other | Further reports of the other |
|---|---|---:|---:|---|
| 0 | Source | 140 | 139 | 140, 142 |
| 0 | Blank | 149 | 139 | 140, 142 |
| 7 | Source | 139 | 138 | 140, 141, 141 |
| 7 | Blank | 139 | 147 | 149, 150, 150 |

At 7 the peer has advanced two credits beyond the last delivered mark on both arms when the purchases clear. The first new report closes that gap. At 0 the peer has no such gap. Subtracting each receiver's own last report removes the difference on all fresh reports. Moving the reference one local receipt earlier also gives equal advances. The first unequal advance to the first new report uses a reference **19 receipts earlier** at 0 (22 versus 19) or **30 earlier** at 7 (31 versus 32). The reader reconstructs the full report lists by passing the latest credits along each paid contact and checks them against the native registrations.

Thus a work reading based jointly on future job prices, next payees and all present three-receipt phases can use this comparison. A common calibrated price for an exterior triple of grants, conserved through the payments, gives one such triple of source work. As in the [history control](../README.md#what-this-buys-for-the-source-budget), absolute records can still change the inferred price. Equal phases establish no conversion to proper time or active stress.

## A third receipt that separates the trials

There is a receiver V whose own earlier signed entries and even its earlier reports of a second observer U agree in both trials. U's absolute count also agrees. After clearance, **the next report reaches V from the same payer at the same local receipt number with a different value**.

We found this pair by searching the books. We then ran the native experiment with the monitors at U (address ending 788128) and V (…576131). The [registration](native.py) checks every signed entry against the original books on both collars and traversals. It gives [these reports](marks.json), independently reproduced by matching the individual payments in the archive.

| One new grant at | Arm | Payments | U's receipt count before and after | Reports of U at V's receipts 1, 2, 3 | Advance since 2 | Old credits still unseen |
|---|---|---:|---|---|---:|---:|
| 2 or 25 | Source | 100 or 99 | 105 | 94, 97, 103 | 6 | 2 |
| 2 or 25 | Blank | 100 or 99 | 105 | 94, 97, 102 | 5 | 3 |
| …576139 | Either | 15 | 105 | 94, 97, 100 | 3 | 5 |

V's earlier word is `04 05 00`. Every fresh word at V is `04 01`. The first fresh receipt comes from …576152. V was eight credits behind at clearance in every case. The advances are delayed reports of U's old receipts. U makes no further payment and receives none. Both the initial gap and the new activity at U are therefore insufficient to predict how much V will learn. A test based only on 0 and 7 would miss this distinction.

**Which earlier report decides the result?** Write $m_i$ for the latest mark of U at home $i$ at clearance, zero if none. For one moving surplus that leaves U idle, each successive payment carries the greater of the mark just delivered and the payer's earlier mark. Thus the report at any recipient is the maximum of the $m_i$ on the visited prefix including the recipient. This follows by induction, even on revisits. The reader reconstructs each $m_i$ by matching issues with receipts. On the two full paths the largest mark before observer 8 is 100. Observer 8 already holds 103 or 102. No later payer raises that mark. On these two preparations the answer to a single question at 8, whether it has seen U's credit 103, predicts V's third report. Exchanging this answer to make the prediction is separate from the paid release.

**A forecast made from the full path.** Start a new grant at …576139 on a fresh copy of each cleared trial. The last 15 payments of the path from 2 use no home from the discarded prefix as a payer or final recipient. Thus the grant replaces the first receipt of that segment at the same job and the remaining path follows unchanged. The greatest earlier mark on this segment is 100 in both trials. We predicted the last row before taking this shorter reading. The native registration verifies the precise suffix and the two reports of 100.

A description keeping only the next jobs, the three-receipt phases, V's complete local word with this peer and the two endpoint counts loses a comparison that V can perform. Keeping the relevant earlier reports suffices for these silent-peer releases. This result identifies a measurable memory. Its contribution to the physical source budget remains open.

Run `python3 -IBS native.py` here for the independent reading. Use `python3 -IB native.py --acquire` for the two registrations of the source and blank on both collars in both orders.

**Can one observer predict all the arrivals?** In the [453-caller test](MENU.md) V receives 92 reports. A single earlier comparison at 61 predicts which value it will get on the 39 paths through observer 8. None of the 92 visits 61.

## The integer comparison

Count everything from the common primed preparation, **including** the donor's three issues. Let $c_v$ be the source minus blank issue difference at home $v$, divided by three. Matching the next payees requires integer $c_v$. Each neighbour receives exactly $c_v$ additional payments from $v$ by cyclic order. Let $g$ be the signed difference of the later exterior grants. Equal job prices require

$$
3c_v-\sum_{u\ \mathrm{paying}\ v}c_u=3\,\mathbf{1}_{v=2}+g_v .
$$

Take $c=3x$ with `x` from [the prescription](order.json), in the same order as the earlier comparison, first 47 interior homes and then 21 rim homes, sorted separately. Elsewhere set $x=0$. The displayed equation now defines the grants. Its positive and negative exterior parts give the two bills. The replay checks the equation, the actual issue counts, every matched receipt, and the opening and closing differences. The common surrounding infill is silent. Complete turns and funding in triples make the phase agreement exact. The integers were selected by a bounded optimization. No minimum grant cost is claimed.

## Why six extra payments are necessary in magnitude

Consider any cleared comparison on this same opening with equal job prices, payees and receipt phases. Use grants only at depths six and seven after formation. Require no collector payments and no difference in issues outside the 454 homes covered by the archive. These are the scope limits for the bound.

1. Outside depth seven, a home with no issue difference has no receipt difference. If only one possible contributing neighbour remains, its $c$ must vanish. Apply this rule starting outside the 454. The registered contacts eliminate 55, 45, 48, 54, 51, 47, 40, 26, 14 and 6 homes, leaving exactly the first 68.
2. Phase agreement implies that at every home the sum of the incoming $c$ values vanishes modulo three. Starting outside the 68, the same single-neighbour test now works modulo three. It eliminates 16, 13, 15, 12, 8, 3 and 1. Hence $c=3x$ is necessary.
3. On the 47 interior rows, $3x_v-\sum_{u\ \mathrm{paying}\ v}x_u=\mathbf{1}_{v=2}$. Sum the rows selected by `odd` in the prescription. The row for 2 is selected. Every one of the 68 columns has an odd coefficient in the sum, as the reader verifies. Thus $\sum x_v$ is odd.

The difference in payments **after** formation is $9\sum x_v-3$, necessarily six modulo eighteen. The observed difference attains six. At observer 2 the lifetime receipt difference is $9x_2-3$, also precluding equal absolute readings. The bound concerns counts. Different schedules or clock calibrations need their own elapsed-time comparisons.

Run `python3 -IBS compare.py` here. Use `python3 -IB compare.py --acquire` in the reference environment for both collars and both traversals.
