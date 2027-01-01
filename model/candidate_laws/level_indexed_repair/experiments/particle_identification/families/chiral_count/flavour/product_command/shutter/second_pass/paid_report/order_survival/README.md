# Can the catcher keep the old order and read its phase later?

**No, on these six order alternatives.** Even a proposed quantum detector with uncertain outcomes cannot reveal relative phase between two orders if the same run still lets the catcher read which order arrived. This restriction holds for any Hilbert space dimension and any supplied coherent preparation on those alternatives. It leaves a test before the order has been recorded open.

## 2a and 2b · One book after both measurements

Use the [second triple](../../README.md) and the [three paid questions](../README.md) on the two Level 202 collars. On its 69-entry final book, catcher 33363974 can answer both questions in a single reading.

* Which courier paid first, second and third? Use the signed incoming doors at entries 8–10, credits 5–7.
* Did I pay each buyer before it paid me? Compare the directions in the pairs of entries 11–12, 13–14 and 15–16. Each buyer reads the reciprocal order on its own book.

The [reader](check.py) recovers both answers after all 393 further payments. All three comparisons agree with the buyers in **36 of 36** trials across two receipt priorities, six orders and three supplied reporting programmes. The two collar widths reproduce the same archive. Any two of the three original incoming doors distinguish every pair of orders. A smaller comparison also works. The middle courier alone leaves three of fifteen pairs tied. Combining that courier with **any one** buyer's bit resolves all three under direct or inverted reporting. Under blind reporting even all three buyers together leave fifteen ties. The catcher still reads its original order in every case.

The operative distinction is on the catcher's signed receipts. No remote address, external preparation name or scheduler reading enters its decision. The [payment rule](../../../../../../../../../../SPEC.md) appends to the local book. Every subsequent valid finite continuation preserving this journal also permits the old answer and any later local reading to be reported together. For a different reader require an actual comparison or joint accessibility. The mounted questions use a local reporting programme. Ordinary service alone need never consult this old record.

## What this excludes

Take a common quantum description of a specified continuation. Let the complete outcomes be the retained answer r and later result y, including failures to report. Pull the joint effects F(r,y) back to the input, so they are positive and sum to identity. This permits feedback inside the procedure. Let A and B be unit vectors in two different calibrated order supports. On A the wrong order has probability zero, so each positive F(r,y) with that order annihilates A. The same holds for B. Thus every matrix element ⟨A|F(r,y)|B⟩ vanishes. For any r at least one of the two orders is wrong, so this argument covers every joint outcome. The proof extends to arbitrary supports with certain readings. Summing over r preserves the zero.

Consequently the complete later distribution is unchanged by removing all coherences **between** orders. The conclusion applies to a sum versus a difference even if the detector is balanced on each definite order. It says nothing about coherence within an order. It assumes the same instrument and conditional preparations on the tested supports, with no extra label telling it the phase. A programme that changes an independent input can change a reading by that route.

## A quantitative control for a different apparatus

If the retained answers have distributions p and q on orthogonal A and B, the total variation distance between the later distributions on (A+B)/√2 and (A−B)/√2 is at most

    Σᵣ √(pᵣ qᵣ).

Indeed the joint probability difference is twice the real part of the cross term. Positivity bounds the absolute cross term by the geometric mean of the two basis probabilities. Sum first over y by Cauchy–Schwarz, then over r. Discarding an answer can only reduce total variation. If a binary decoder reads each order with error at most ε ≤ 1/2, grouping outcomes by its decision bounds the expression by 2√(ε(1−ε)). For errors α,β the grouped expression is sin(arcsin√α + arcsin√β).

An apparent fringe on just the detected events must also account for losses. If the two success probabilities are s and t and the conditional distributions are f and g, then total variation including a single failure flag is at least max(s,t) times the conditional total variation. For s≥t, use ‖sf−tg‖₁ ≥ s‖f−g‖₁−(s−t) and add the difference of failure rates. In particular no positive-rate selection restores a phase fringe when order is certain.

This is sharp for the inclusive test. Use four supplied effects vvᵀ/2 with v=(a,±b),(b,±a), a²+b²=1. The first versus second pair reads the order with error b² when a≥b≥0. The sign reads the phase with contrast 2ab. The exact control gives zero contrast for perfect order and 24/25 for error 9/25. These effects calibrate the inequality only. A physical phase test would require a common analyser on alternatives for which **no** perfect which-order answer remains jointly available, for instance before the distinguishing receipt is copied. Hiding the buyer's report alone leaves that answer intact.

Run `python -IBS check.py` here with Python 3.11 or later. The [native replay](../acquire.py) also checks the concatenated entries against the actual final book at both widths.
