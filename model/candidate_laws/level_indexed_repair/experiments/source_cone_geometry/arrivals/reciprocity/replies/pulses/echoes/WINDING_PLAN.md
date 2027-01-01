# Can the receipt dial keep the same rate at both ends?

This is a test of level-indexed repair v0.1. The final law remains open. Use the [two local clocks](README.md) to test one proposed physical interpretation of the supplied dial. The [clock proposition](../../../../../../../../../../paper/executable_observer_construction.tex) specifies a third of a turn per receipt, with a lap counter. It supplies no duration per receipt.

## 2a · Keep the winding, allow a periodic correction

At each observer assume a regular interval can be read separately from each of the two repeating inputs, up to a fixed local conversion. This gives equal local steps by the [phase comparison](README.md). Allow an arbitrary correction to the unwrapped receipt count depending on the local pair of phases. It must return to the same value after a complete cycle. Test whether corrected credits can give a common comparison date, up to separate origins and one shared time per corrected credit. An observer-dependent conversion is the alternative.

The [path theorem](../TERMINAL.md) predicts three omissions per eight and one per 21 at 197. A third payer pays at each step. Over 168 steps this gives \(504-63-8=433\) receipts. At 774 one omission per three and three per 55 give \(495-55-9=431\) over 165 steps. A periodic correction cannot change these totals. It can distribute each total evenly by subtracting the accumulated deviation from the mean.

Forecast both input words from the 110 gaps ending at dispatch 120. Test the next 560 gaps. Count receipts of all three kinds in the local books. Check the predicted sums on every complete window within the test. Check the corrected rate at every gap. The paper's sector should advance by one at 197 and by two at 774 per complete rotation of the pair. Test whether the pair and sector together repeat after exactly 504 and 495 steps respectively. Dropping the sector should give earlier repeats.

## 2b · A cutoff between two successive marks

Write \(A_i=i\) and \(B_j=c+bj\) for the comparison dates of the first issues of dispatches \(120+i\) at 197 and \(120+j\) at 774. The proposed common conversion forces

\[
 b=(431/165)/(433/168)=72408/71445.
\]

For \(N\) gaps at each clock, the [sharp order bound](BOUNDS.md) for a fully served seven-contact route requires \(N- (N-7)b>0\) at this ratio. Its sign should change **between 526 and 527**. Verify that every strict order comparison permits this ratio at 526 and a specific pair excludes it at 527. Give \(b=1\) and the reciprocal ratio as controls and check the full order against the direct route. Identify which assumptions the comparison can distinguish and which remain open.

## 1 · Opening

Use a longer supply on the same complete Level 3 placement one. Use the same contacts, priorities in both orders, five marks, seeds 55733 and 56503 and a stock budget of nine per working home. Use the [reserve rule](settle.py) for 680 visits. Allocate 19,980 extra units to the apparatus, leaving 420 at 0 above its resident. No later operations. Require full settlement under both traversals with matching fingerprints. Keep the two readers and the six intervening books. Neither the order nor the number of calls of the simulator gives a clock reading.
