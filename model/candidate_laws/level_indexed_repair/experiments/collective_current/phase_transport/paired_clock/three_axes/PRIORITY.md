# Which observer can see the intermediate tick?

**2a and 2b.** On the [four-mark experiment](README.md), changing **only U’s** priority changes U’s intermediate report on the ninth return. None of the six settings changes a single entry at B, including its fourth source mark. Thus these clock marks cannot calibrate the local interval between U’s two adjacent receipts. The [different result on changing B](../period_bounds/dispatch/OFFSETS.md#change-which-receipt-brings-the-news) requires keeping track of the recipient of each change.

## What to compare

Use mask 28, bounded 202, rotation one, initially decreasing priority. Register U 65158 and B 65155 directly. Keep B’s priority fixed. At U rank the three incoming contacts in all six ways. B pays on U’s side 2, another neighbour W on side 1. U24, U25 and U26 mean the 24th, 25th and 26th receipts in U’s book.

| U’s priority | Number of settings | Latest B credit known at U24,U25,U26 |
|---|---:|---|
| B before W | 3 | 24,27,27 |
| W before B | 3 | 24,24,27 |

The [replay](priority.py) predicts U's local order and both sets of credit marks from the original 85 books by matching directed ordinals. For each credit it takes the largest peer credit in its recorded causal past inside that panel, using zero for no report. Paths outside the panel could have added information. On the tested window the native comparisons confirm all these predictions. All **84** other retained payment books, including all **56** entries at B, agree byte for byte. The comparison runs both collar widths with opposite traversal orders through settlement.

## Why an exterior credit mark is blind to this swap

In ordinary service the count, ready door, mask union and highest known credit of each peer after a receiving visit are independent of the order of that visit’s receipts. There is no intervening issue by this receiver. Induct over successive payments grouped by service visits. With fixed funding and no feedback from ordered records, all later outgoing contacts carry the same marks in all six cases. The other readers’ intermediate clock fronts therefore agree whenever their priorities are unchanged. This is a statement about the [clock channel](../../../../../service.c). A first-copy page can carry an order change on [other preparations](../../../../order/README.md).

A maximal consecutive receipt group is visible in this preparation. Each working register already has a resident unit. A receipt leaves enough for an issue on its next sending visit before another intake. Within one group, changing priority therefore just sorts the contacts, with no need for a service timestamp. Neither B nor U gets the duration between the two receipts from this argument.

Run `python -IB priority.py` with the reference dependencies and a C compiler. The ordinary book comparison is at the retained cut, even though service continues to settlement.
