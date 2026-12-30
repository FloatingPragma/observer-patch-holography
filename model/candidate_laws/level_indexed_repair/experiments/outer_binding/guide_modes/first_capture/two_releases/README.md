# Can two releases keep the guide moving?

**At most 43 payments in total.** On this particular 31-site guide with two returners, even using the first catcher as an extra relay cannot sustain a circulating pair. Observers can spend one grant less at each of two final catchers. [One-release comparison](../README.md) · [Paid histories](books.json.gz) · [Exact enumeration](read.py) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-guide-releases)

### 1, 2a and 2b · Which records survive?

Give every line station and the two returners at offsets ±6 one resident. Leave every other site vacant. Release two additional units at any two line stations, including twice at the same station. Take all opening doors, and give no later funding during the trial. Count the issues paired with receipts through clearance. This is a count of agreed transfers. Each site dates its own payments and receipts separately.

| Guide | Attaining launch sites | Final catchers | Total | Turn one initial door | Maximum requiring the first catcher to pay again |
|---|---|---|---:|---:|---:|
| Complete Level 3 | 1323, 2122 | 513, 2161 | 43 | 13 | 43 |
| Bounded Level 202 | 891, 1091 | 19, 2234 | 43 | 20 | 42 |

Together and in either sequential order, the directed payment counts agree. In the explicit Level 202 reuse test, 3 releases first and 295 catches. After 348 releases, 295 itself makes a payment. On each completed trial, independently restored copies let both final catchers make their next issue with one added grant instead of the two required on the original vacant preparation.

### Why the bound covers simultaneous launches

At each site the next outgoing door depends only on the number of earlier issues there. Take a legal terminating service and compare any other legal sequence for the same grants. At the first issue that would exceed the first service's count at a site, every neighbour has paid at most its final count. The site has received at most its final intake and has already issued its final count, so it holds at most one unit. That extra issue is impossible. Applying the comparison in both directions gives equal counts for all completed legal services. One can postpone spending the second grant until the first route ends. Adding it at the start can only leave that first route affordable. The argument concerns counts, with no claim of equal local chronology.

The [reader](read.py) branches on a site's first door and enforces cyclic successors on every revisit. It first follows a single surplus to a vacancy. The first catcher joins the occupied set. Enumerate the second walk on that enlarged set and retain exactly the walks compatible with the doors left by the first. Every working site has an escape path to a vacancy in at most two contacts on these mountings. An infinite walk would visit some payer infinitely often, hence all its neighbours by cyclic service, contradicting escape. Trying the longest compatible pairs first skips only pairs unable to improve the bound. The reader authenticates all reachable doors against the guide and checks the maximizing histories using bilateral receipts.

This closes the two-release lifetime question on this mounting. The retained payments can fund later work. Neither the count nor the static response modes establish a continuing matter wave or hydrogen-like levels for OW-31. Other preparations, larger populations and other guides remain separate questions.

Run `python3 -IBS read.py` for the exhaustive bound and receipts, and `python -IB acquire.py` in the law's NumPy environment for the [native comparison](acquire.py).
