# Three books recover the command order without timing marks

**Ada and her two paying neighbours recovered all 32 letters and
the corresponding receipt credits in each of six runs.** They
needed no grant boundaries, source log, completion signal, message
length or common clock. The experimenter supplied the protocol
and the opening budget. The observers compared their retained
books after clearance.

[Plan](UNCUT_PLAN.md) · [Reader](uncut.py) · [Uncut books](uncut.json.gz) ·
[Tests](../../../../test_late_pulses.py)

## 1 · Substrate

Use [level-indexed repair v0.1](../../../../RULE.md) on complete
spheres with placement one and opening four. The final law remains
open. After cold settlement add three units at exactly one of
Ada's two neighbours and clear before funding the next letter.
Donor A faces 0 on Ada's side 0 and B on her side 1. Both
neighbours work. No one marks the grant in a payment. Each
observer has a single book starting at the original opening.

## 2a · Observer measurements

Each donor counts issues minus receipts, starting at zero.
Ignore record highs through three. Group each next three record
highs together. Require three consecutive entries using the three
different outgoing doors. Report the ordinal of the one toward 0
on that contact. Reject an incomplete or broken group.

**Proof.** Write \(d,r\) for the donor's cumulative debits and
credits, and \(g\) for the number of grants it has received.
Its balance is \(4+3g+r-d\). At least one unit always remains.
Thus \(d-r\le 3+3g\), with equality at clearance. When that donor
alone gets the next grant, every other worker still has one unit.
It issues three times before it can receive anything. These three
consecutive debits reach the next three record highs and use
every door once. No other payment can set a new high until a
further grant at that donor. This also covers two successive
grants at the same donor and an arbitrarily long intervening
payment history. The detector uses only the book to locate these
entries.

## 2b · Shared events

Ada counts the receipts from each donor separately. Match them
to the corresponding issues by contact ordinal and check every
payload. The marked issue from each triple is Ada's first receipt
of that grant. Sorting the matched entries by **Ada's own credit**
orders all the letters. This proves an order for these contacts,
without assigning a duration to a credit. The proof uses the
three books and assumes the specified preparation. It supplies
no additional transmission of those books by the payment rule.

The reader received only the three byte strings and the two
local contact correspondences. For each grant we withheld the
first new receipt at 0 and its payer slot until scoring. Both
receiving priorities gave exact agreement. Reversing independent
work also reproduced each archive. The table gives the first
four marked credits and the last one for ordinary priority.

| Level | Seed | A, B | First four | Last | Letters recovered per priority |
| --- | --- | --- | --- | ---: | ---: |
| 0 | 109041 | 3, 11 | 99, 106, 112, 116 | 250 | 32 |
| 1 | 109042 | 9, 7 | 575, 583, 591, 599 | 802 | 32 |
| 2 | 109043 | 33, 7 | 2505, 2514, 2527, 2534 | 2761 | 32 |

The 192 comparisons use three messages under two priorities.
There is no sampling claim about other protocols. In particular
the sequence of receiver slots can change with priority.

**Controls.** Two units per grant leave at least one incomplete
triple in all six settings. More stringently, alternate two and
four units separately at each donor and give three on its last
visit if unpaired. This preserves the funding of each donor and
the final totals on every observed slot. All six books at the
donors across the three ordinary-priority runs together have
96 proposed triples. The numbers broken on Levels 0, 1 and 2
are **25, 27 and 25** out of 32 respectively, repeated under
reversed priority. The detector rejects every such run. It does
not certify that all alternative funding schedules would fail.

We also stripped every boundary from the [67 earlier witnesses](MATCHES.md),
including cold clearance. The same comparison recovers every word
and the same seven-value reading, including the two words with
a silent interval at Bea. The additional observer contributes the
other payer's originals. The calculation of a weak return from
this recovered word still uses the supplied doublet. A physical
response of the retained pattern remains open.

## Replay

Run `python -IB uncut.py` here with the native build dependencies
to repeat both work orders. Use `python -IB uncut.py --read` to check
the contacts without the kernel. Each entry contains the setting,
door correspondences, uncut books, withheld receipt list and
replication fingerprint. SHA-256 of the uncompressed JSON is
`61e778d29cf08cdbddc81dd1435db80853aef1da0c97f70773aaa89abd33168b`.
