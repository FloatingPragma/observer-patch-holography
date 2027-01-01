# Can one preload produce the records of separate grants?

**1 and 2a · OPH-15 and OW-26 calibration.** A repeated word can be recovered from [five joint experiments](FIVE.md) or [nine local books](HUB.md) on a source that clears one grant at a time. Do the four books in one experiment certify how the units entered? On [level-indexed repair v0.1](../../SPEC.md), **seven fresh units at 0 can enter together** and produce the same signed books as a sequence of individual grants. Eight cannot. The final law has not been found.

Use the [same four homes and known warm-up](README.md#what-the-observers-compare). Read the complete signed books, including all issues to 640, with directed tickets matched by ordinal. Hold one resident at each home. A **visit** here means a native opportunity to pay through up to three doors, not a unit of elapsed time. Between successive visits of 0 all leaves have one opportunity to pay. The hub has no other working inlet. Allow any extra funding of leaves, retaining all their issues. Compare the resulting books from the settled warm-up through settlement to books possible when one grant always clears before another. Funding logs are withheld in that comparison.

[Checker and acquisition](admission.py) · [Three controls in both service traversals](admission.json.gz)

## Why seven is the limit

In a cleared history each receipt is followed by its onward issue. In particular 0 never has two adjacent receipts. If a leaf returns a payment immediately on the receipt that brought it there, the very next entry at 0 after sending it must be the receipt of that return. These are necessary conditions on the four books, independent of how the simultaneous experiment actually scheduled the payments.

Call the next three payees of 0 in order $A,B,C$. Number each leaf's phases locally as first collector, second collector, return. After a full visit at 0, each leaf must issue at least once at its next opportunity because it just received a unit. In a history with the required books, at most one leaf may return in this intervening visit. Neither $A$ nor $B$ may start with a return, since 0 already entered another issue before receiving anything. The same restriction holds for $A$ in a visit paying just $A,B$.

**Four full visits in succession are impossible.** The [finite check](admission.py) starts with all 27 leaf phase triples. At each full visit reject a return phase at $A$ or $B$. For each remaining triple allow one to three issues independently at each leaf. Reject more than one return and advance the phases by the issues made. This deliberately allows more choices than the native stocks may permit. No branch completes the fourth full visit. Hence 0 cannot have nine surplus units at the start of a visit. Nine would fund three full visits and every leaf returns at least once during those three, funding a fourth.

**Suppose eight fresh units are admitted at once.** The first two visits are full and the third pays at least $A,B$. Then $A$ must already have returned in the first two visits. Otherwise its two or more issues without a return leave it on the return phase for the third. The extra unit makes that third visit full, so $B$ too must have returned during the first two. This uses both available returns. Thus $C$ issued at least twice without returning and began on the first collector phase.

That phase forces a pending receipt at 0. If 0 had previously issued, its last issue was to $C$. Before $C$ receives again it must have issued after that receipt, or its book would show adjacent receipts. Its last issue was a return because its next phase is first collector. This return has reached 0 after its last issue and is still unspent. The native lane order puts the intervening leaf service before the new hub visit. If 0 had never issued, $C$ could not initially have been on the first collector phase, as checked at all recurrent openings. Reaching that phase before the first hub visit again requires a return. Thus 0 must have at least nine surplus units including the eight new ones. This contradicts the four-visit bound.

In $216k$ grants at the matched totals, 0 has $162k$ issues and $108k$ receipts. Its funding must supply the difference of $54k$ units. Hence at least $\lceil54k/7\rceil$ separate admissions at 0 are necessary. This is a lower bound on their number. Sharpness below concerns the size of one admission.

## Controls and limits

Start an ordinary traversal of the 216 opening and buyer pairs with
$$
 7,65,0,0,7,0,0,33,0,0,0 .
$$
On a second copy clear the first grant at 7 and stop after 65 pays 0. Add seven units at 0 in one admission. Give 0 its next visit, then add one at 7. After the next two half-services add one at 33 and clear. Continue with the same remaining 205 individual grants. The [native records](admission.json.gz) agree exactly on all four books, both registered clock histories at 0 and 7, and the final doors. The passive reader returns the reference histogram. The control log at 0 distinguishes seven units at local entry offset 7 from seven separate funding events. Both native traversal orders agree.

In a third experiment preload 54 units at each home after warm-up. The issue and receipt totals still match. At 0 the book now contains 62 adjacent pairs of receipts, impossible under the clearing protocol.

Thus the native process rules out a single preload as the source of these complete books. A controller or an independently established source must supply repeated admissions. This test leaves the distribution of those admissions open. It does not establish an equivalence of the two preparations under every later intervention.

Run `python3 -IBS admission.py` here to verify the archive and the finite bound. Run `python3 -IB admission.py --acquire` in the reference environment for a byte comparison.
