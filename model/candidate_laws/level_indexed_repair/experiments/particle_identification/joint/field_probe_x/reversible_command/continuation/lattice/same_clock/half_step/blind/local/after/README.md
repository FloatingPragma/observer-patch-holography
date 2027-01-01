# Can N hear how two replies are paired after preparation has settled?

**2a and 2b · Level 202 · level-indexed repair.** Yes. N sends a single batch.
N and W can both tell whether two replies arrived in the same group.
Neither could tell from their pooled books before the operation. There
is no payment program after the batch, no hold and no remote clock.

## Preparation

Use the [two free collars](../../../../peer/free_release/README.md) with
N (33358336), W (32670721), P (33363969) and Z (33358343). Each begins
with one unit, the exterior empty and the books blank. N and W face
one another. P and Z face the outside buyer immediately before N in
their payment cycle. The six outside buyers start one position either
side of the return door, tested both ways.

Prepare one bit per branch. For 1 give its unit to the branch, which
pays its outside buyer and advances to face N. For 0 give that buyer
the unit directly. Clear each separately in either order. Give W two
units and let all payments finish. N has received from W and paid W.
The starting stocks for inquiry are identical in all four cases.

Compare equal mixtures of 00 and 11 against 01 and 10. Each individual
signed contact book and local funding history has the same distribution
before inquiry. N and W together have identical books including registered
credit marks in **all four** preparations. Pooling the two branch books
would already expose the pairing. The two mixed settings also reproduce
the [earlier calibration](../../strict.py) readings (1, 0) and (1, 2)
for 01 and 10 respectively.

## A single operation

Give N six units. N counts subsequent issues before each reply. W reads
N's carried credit on W's third lifetime receipt. Each channel alone
returns equally often after three or six issues under both mixtures.
N sees coincident counts always in one mixture and never in the other.
W can predict coincidence by asking whether its mark differs from three.

| Preparation | P, Z at six | W mark | P, Z at four | W mark |
| --- | --- | --- | --- | --- |
| 00 | 6, 6 | 2 | 5, 5 | 4 |
| 01 | 6, 3 | 3 | 6, 3 | 3 |
| 10 | 3, 6 | 3 | 3, 6 | 3 |
| 11 | 3, 3 | 4 | 3, 3 | 4 |

N pays P, Z, W in that order. At six, W sees one prior receipt by N,
one new reply by W and one more for each early branch. All 22 transfers
have identical directed totals across settings. At four with two late
branches N must receive both before paying W again. W loses the distinction
between 00 and 11.

As a separate control, launch on N's own first issue with W's last payment
still pending. The completed books are identical to those obtained after
full clearance. N needs no indication of global clearance. The apparatus
supplies the batch and the preparation pairing. Ordinary routing explains
the comparison. It establishes sensitivity to relative reply timing,
leaving quantum phase open.

## Why shuffling funding alone has limits

From fixed hands and stocks, clear the same total grants per site in
two orders. Suppose one issuer is first about to exceed its completed
issue count in the other run. It has received at most the other run's
grants and arrivals, since every sender is still within its completed
cyclic prefix. Its stock is then at most its other final stock, at most
one. It cannot issue. Interchanging runs proves equal counts, hands and
stocks. Thus a fresh batch at N after clearance gives the same contact
sequence under ordinary alternating service. The first active lane is
forced. Past marks may still differ. If the complete pooled histories
including marks also match, deterministic continuation preserves equality.
The preparation above changes **where** grants enter.

Run `python3 -IBS check.py` for the observer comparison and independent
replay. `python3 -IB acquire.py` checks all 128 native trials against
`books.json.gz`. Both mountings agree and are stored once.
