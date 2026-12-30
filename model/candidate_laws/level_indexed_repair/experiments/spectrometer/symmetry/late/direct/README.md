# Can each observer predict a return on the other's clock?

**Ada and Bea can each recognize a three-unit release from
one end of their contact. In 96 cases the recipient could also
say in advance who would pay it next. Every forecast was right.**
The receiver counted one credit. The sender counted one, two or
three. The extra credits reveal replies from other neighbours.

We used [level-indexed repair v0.1](../../../../../RULE.md).
The final law remains open. This comparison identifies clock
events. The duration of a credit in physical units remains open.

[Plan](PLAN.md) · [Uncut books](direct.json.gz) · [Acquisition](capture.py) ·
[Reader](read.py) · [Ordinary openings without grants](COLD.md) ·
[Withholding a whole book](EXTERIOR.md)

## 1 · Substrate

Use complete spheres, placement one and opening four. After cold
clearance supply three units to Ada (A) or Bea (B) and clear again.
Test 96 letters at each level, both with and without a separate
three-unit grant at a third station before every letter. Clear
after every grant. Reverse the receiving priority and repeat.
Reversing independent work on each bank gave the same evidence.

| Level | Seed | Ada | Bea | Third station |
| --- | --- | --- | --- | --- |
| 0 | 109051 | 0 | 11 | 3 |
| 1 | 109052 | 0 | 7 | 9 |
| 2 | 109053 | 0 | 7 | 33 |

Unlike the [earlier comparison](../UNCUT.md), the two payers here
share a reporting contact. Each uses only its own book. Withhold
every grant annotation, all laboratory boundaries, the programme
and the other books until scoring.

## 2a · Observer measurements

**Which command?** On the \(n\)th receipt from the peer, let
\(p\) be the number of cyclic steps from its reported first door
to the door on the ticket, from zero to two. The payer is on debit
\(d=3(n-1)+1+p\). The report of the latest foreign credit is the
payer's credit \(c\) at this issue. A direct payment carries the
sender's own current count. No indirect report could exceed it.
The payer knows both numbers independently.

Keep one count \(g\) per payer, initially zero. Mark the contact
when \(j=d-c-3-3g>0\), then increase that payer's count by one.
Before any grant at that payer the parked unit forces \(d-c\le3\).
Each grant starts from one resident and adds three. Its first
three payments use all three doors at the same credit. At the direct
one, \(j\) is precisely its position in that triple. Thereafter
the balance bound applies with the updated count. Grants elsewhere
cannot trigger it. This proves recognition in both directions
without a clock for the grant boundaries.

The two readers matched all 17,216 direct contacts, including
the reconstructed sender debit and credit. Both found the same
**1,152** marked contacts in the right order. The three programmes
were reused across the four settings per level. We checked the
other two receipts of every triple, 1,220 later and 1,084 earlier
in the payer's own order. Some of these are comparisons of existing
records. The next test requires a later event in the causal order.

## 2b · Shared events

**Who pays next?** Call the payer U and the receiver V. At the
marked receipt require \(j=1\) and V's next door, known from its
last issue, to point to U. Predict that V next pays U and that
its very next receipt comes back from U.

Only U was able to issue at the start. All three of its neighbours
therefore receive exactly one and pay exactly one. V pays U.
The other two neighbours may or may not do so. If \(k\) reply
in all, U spends \(k\) units starting at the same door as before,
so the first goes back to V. No other neighbour of V can be
funded at this point. That would require a four-cycle through
U and V, excluded by the checked contact charts. The path
V receives, V pays U, U receives, U pays V, V receives is
confirmed by both books.

| Increase in U's reported credit | Other replies | Returns at V's next credit |
| ---: | ---: | ---: |
| 1 | 0 | 36 |
| 2 | 1 | 54 |
| 3 | 2 | 6 |

V thus measures how many other neighbours replied, by subtracting
the first reported date and then one. It need not know which
neighbours. We checked all 96 answers against their books.
Assuming a single reply would miss 60. These are counts on fixed
openings with overlapping histories, with no sampling inference.

**Clock consequence.** On Level 1, ordinary priority with the
third station active, Bea's tickets 420, 430 and 629 to Ada
start such exchanges. Her starting credits are 1195, 1219 and
1765. Ada receives at 1253, 1280 and 1877 respectively. The
pairs of elapsed credits (Bea, Ada) are (1, 1), (3, 1) and (2, 1).
With uniform credit periods, treating Bea's reported credit as the
exact time of each issue would require a common ratio under a fixed
travel delay.

The same contacts also test a weaker assumption. Let the credit events
of each observer be uniformly spaced throughout this run, with period
ratio $R=P_{\rm Ada}/P_{\rm Bea}$. Let Bea issue at any phase between
her reported credit and her next credit, allowing ties at either end.
Ada's receipt itself is a credit event. A common Bea-to-Ada travel delay
cancels between two contacts. If their reported counts advance by $b$
at Bea and $a$ at Ada, then $b-1\le aR\le b+1$. The starts of tickets
420 and 430 give $23/27\le R\le25/27$. Ticket 430 and its return give
$2\le R\le4$. The bands are disjoint even with independent issue phases.
This tests the fixed-delay and uniform-credit-period assumptions together
on this run. [Exact comparison](../../../../../test_direct_clocks.py)

If each uninterrupted group of receipts, an intake, costs time
\(f_X(k)\) depending only on the reader X and group size \(k\),
these comparisons instead require
\(f_{\rm Bea}(1)=f_{\rm Bea}(2)=f_{\rm Bea}(3)=f_{\rm Ada}(1)\).
Here the incoming replies to Bea form one group, while Ada's
new group starts with the single response from Bea. We place a
group date at its first receipt. This motivates the [cold
test](COLD.md). Variable delays, local processing and clocks
depending on earlier events remain alternatives.

## Reproduce

Run `python -IB capture.py` here with the native compiler and
NumPy, then `python -IB read.py`. In order of increasing register
number the archive retains the six uncut books. Direct fields
are in Ada, Bea order, followed by the withheld grant key and
replication fingerprint. SHA-256 of the uncompressed JSON is
`d97448f5dd73595a437c3d61a9e6d1055db67b3d95f6e0213b59781f70e2d8ac`.
