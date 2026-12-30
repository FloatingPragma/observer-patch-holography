# Testing the time order without reading a scheduler

The first delayed releases exposed a limit of the single-catcher calibration.
The following test uses a second acquisition after inspecting those records.
The same guide and five marks stay installed. The full clock comparison
would need an independent period and a physical range.

Call the junctions A, B and C in ring order. Each has an inlet and
a predecessor. Write I when it pays clockwise after only the inlet,
P when it pays clockwise after only the predecessor, and X when both
receipts precede that payment. Under X either receipt could have financed
the first issue. The local book records both receipts before that issue.

At least one I is necessary. Otherwise each first payment on the ring
would require the preceding one. Any of the remaining 19 triples can be
prepared. Launch all I arms together. For a non-I arm let d be its
clockwise distance in junctions from the closest preceding I. Delay the
launch by d complete service cycles for X or d + 1 for P. Indeed, the
first signal advances two contacts per cycle through the intervening
junctions. The launch delays set up a comparison and stay outside
the detector. The three fixed source paths have equal contact counts.

## Predictions before the 19-order test

With the original five source marks, let each **triple** of readers pool
only the three first receipts and retained pages. Predict all possible
funding assignments, retaining both choices at a pool. Test all 19 orders
in both launch directions with ordinary priorities and with only C's
inlet and predecessor interchanged. Test the nearer and farther triples
separately. Score against the complete matched payment histories.

1. With inlet priority at C, IPI and IPX leave the same three readings.
   The former has one possible assignment and the latter has two.
2. With predecessor priority at C, each triple identifies the source
   direction and all three letters in all 38 cases. This recovers the
   whole set of assignments, including any irreducible ties.
3. Interchanging only those two priorities leaves all directed payments
   and their multiplicities unchanged.

[First design](PLAN.md) · [Finite detector](decode.py)
