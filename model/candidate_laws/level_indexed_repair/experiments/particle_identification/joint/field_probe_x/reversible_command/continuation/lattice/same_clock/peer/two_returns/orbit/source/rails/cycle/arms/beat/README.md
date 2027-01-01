# P predicts H’s separate returns from their sum

**2a and 2b · Level 2 and bounded Level 202.** P is station 0. H is 33 on Level 2 and 3 on the bounded patch. After the opening, no one supplies a further unit or chooses a command. **Twenty-seven consecutive differences of H’s delivered credit suffice to predict whether each branch will pay H in each of the next 168 groups**, even when P has lost the starting position. Twenty-six leave two possible answers in the same book.

[Native records](free.json.gz) · [Opening](acquire.py) · [Independent replay and forecasts](check.py)

## One longer branch

Use the [four arms](../README.md) without the opening offsets. Give one resident to each worker and 1,024 extra units each to P and H. All masks are blank. Give C’s outer station a new neighbour at one of its two absorbing doors. This eleventh worker starts facing back. Keep the other exits absorbing. D still has two workers. We test both choices of the new contact, both original door orientations and both receiving priorities at each placement. The two traversals agree through settlement.

H numbers groups by successive payments to P. Between those issues H receives one from P and zero or one each from C and D during the tested run of 570 groups. P numbers direct receipts from H. If H's credit on receipt $j$ is $r_j$, P reads

$$
s_j = r_{j+1}-r_j-1 = C_j+D_j .
$$

The [service rule](../../../../../../../../../../../../../../../../service.c) carries those credits. The replay checks both books. One group denotes matched local events, with no duration assigned.

**Two different free periods.** The worker nearest H on either branch issues once per purchase plus once for any return from its neighbour. Each worker advances its own door per issue. After purchases 1 and 22 the three workers on C have the same doors and pending payments. C sends H eight replies per cycle. D repeats after eight purchases with three replies. The [finite check](check.py) enumerates both orientations and checks the first reply too. The totals are coprime to the respective lengths. Every combination of positions occurs once per 168 groups while funding lasts. This is the direct-drive counterpart of the [21-entry path](../../../../../../../../../../../../../../../../openRSI/community/path/README.md).

## What P can predict

Allow P the two periods and D's three replies per cycle. Hide H's record, the absolute dates, the door orientations and both patterns. Number the observed sums locally from zero. Subtract the first six sums from the six starting 21 later. Each difference gives $D_{i+5}-D_i$ modulo eight in the subscripts. These six links connect positions $3,0,5,2,7$ and separately $4,1,6$. Two binary solutions can differ only by constants on the respective parts. Since both have three ones, those constants obey $5a+3b=0$ and have magnitude at most one. Both vanish. Subtraction now gives C.

For instance on Level 2 with both branch orientations set to one, P reads `202002011020020110200201102`. H's next eight C replies are `01001001` and D’s are `00100101`. Starting at 45 or 86 instead, the first 26 sums agree but the next C replies differ. Across all 16 releases the checker uses each of 168 possible starts, withholds the next 168 groups and obtains both streams exactly. The windows overlap. These deterministic checks reuse the same records.

## A beat can imitate the paid comparison

As in the [one-unit test](../SINGLE.md), read one sign per branch by counting its replies over four groups and subtracting one. P sees agreement exactly when the corresponding sum of four $s_j$ differs from three. In each row below use eight windows per comparison, with starts separated by the listed stride. Increase $k$ from zero through eight.

| First group | Stride | Agreements out of eight |
|---|---:|---|
| $16+21k$ | 1 | 6, 4, 2, 0, 2, 4, 6, 8, 6 |
| $3-\mathrm{side}+63k$ | 5 | 6, 0, 6, 4, 2, 8, 2, 4, 6 |

The second row uses disjoint windows, starting at 2 for door orientation one and 1 for orientation two. Each sign is one four times out of eight on **these dates**. After 63 groups C repeats while D is one position earlier in its own cycle. The second row exactly matches the paid sequence starting at lead three. Here no pulse occurs.

The windows were selected after examining the periods. Keep stride five but start at $16+63k$ and C gives three ones in eight windows. Across **every** starting position of a full 168-group tour the pair counts in order 00, 01, 10, 11 are **40, 40, 44, 44**. Thus these signs are independent on the full tour, with C one on 11 of 21 positions and D one on four of eight. The selected counts alone cannot establish a controlled phase change. The apparatus, absorbing boundary and reader remain supplied.

Run `python3 -IBS check.py`. For native reacquisition with NumPy and a C compiler run `python3 -IB acquire.py`.
