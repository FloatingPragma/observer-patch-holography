# Counting arrivals at X over a whole interval

The [two-face detector](CATCH_FIELD.md) recognizes D paying X when exactly one payment occurs. There is a way to lift that timing restriction. The question for the observers is how many times each neighbour paid X **and how many times X paid each neighbour**, even when there is traffic elsewhere or an immediate return cancels the net transfer. They need two corresponding cuts of the same preparation. Neither an elapsed time in seconds nor an observer outside the sphere is needed in the inference.

### Recover the three directed counts (2a, 2b)

On matched copies price the ready doors around the three oriented faces before and after the interval. Keep the ordinary bilateral tickets on their outer boundaries. Omit the three spokes meeting at X from those boundary counts. Subtract the contribution of the recorded outer payments from each measured face change. Call the corrected differences $a,b,c$ in the face order L, D, R. Let $j_L,j_D,j_R$ be the signed net payments **into** X over its three spokes. A payment turns only the payer’s ready door. The two surveyed circuits containing an oriented spoke count it with opposite signs. Summing this fact over the interval gives

$$a=j_L-j_R,\qquad b=j_D-j_L,\qquad c=j_R-j_D.$$

The faces alone cannot distinguish adding one to all three net counts. X closes the missing equation with a local comparison. Price its change in holding $\Delta h$ and subtract the direct grants $g$ admitted at X during this interval. Then $s=\Delta h-g=j_L+j_D+j_R$. Alternatively X can use its total receipts minus total issues for $s$ and withhold the funding record. The estimates agree by the native local stock balance. With both available X can also infer $g$.

$$j_L=(s+a-b)/3,\qquad j_D=(s+b-c)/3,\qquad j_R=(s+c-a)/3.$$

Consistency requires $a+b+c=0$ and divisibility of $s+a-b$ by three. The other two divisions are then exact as well. Since $s=\Delta h-g$, an integer funding range of width at most two selects at most one grant count. The two measured histories differing by three grants below show the limit of this inference. With $s$ and two corrected faces measured, the third is a held prediction.

**Separate incoming from outgoing.** X prices its opening ready door and records its total number $m$ of issues. Its three doors turn cyclically on each issue. Each door gets $\lfloor m/3\rfloor$ outgoing payments, with one extra at each of the first $m\bmod 3$ doors in opening order. Adding these three outward counts to the respective net counts recovers all three incoming counts. This uses neither the order of payments elsewhere nor the identities on X’s individual tickets. [Lean proof of reconstruction, uniqueness and cyclic counting](CatchCurrent.lean)

### What the Level 202 observers recovered

Start at the enrolled source opening. D’s first receipt from B, X’s first receipt, X’s second or third issue and X’s second receipt mark the subsequent cuts on their respective home books. The two funded issue cuts and the return cut are separate continuations of the original catch. Thirteen paid price surveys on disposable copies and both ends of each of twelve possible outer edges supply the measurement. The cuts are supplied by the acquisition. The clocks give local event ordinals and the surveys assume corresponding copies. This experiment uses no fixed delay per edge or global limit on intervening payments. Withhold all individual tickets touching X until after decoding. [Native acquisition](catch_current.py) · [Paid panels, separate perimeter and spoke tickets](catch_current.json.gz) · [Independent reconstruction](catch_current_read.py)

| Interval | Raw face change | Count inferred at X and confirmed by the withheld tickets |
| --- | --- | --- |
| From 1940 opening to X’s first receipt | (0, +3, −1) | D paid X once. Two outer payments contribute to the survey. |
| From B opening to X’s first receipt | (0, +2, −1) | D paid X once. One outer payment contributes. |
| From D’s first receipt to X’s first receipt | (0, +1, −1) | One incoming at D’s spoke, no outgoings. |
| From the same cut at D through X’s third funded issue | (0, +1, −1) | One incoming at D’s spoke and one outgoing at *each* of X’s three doors. |
| From X’s first receipt through its second funded issue | (0, +1, −1) | Two outgoing payments, to R and L, and zero incoming. |
| From X’s first receipt through its next receipt from R | (0, 0, 0) | One outgoing to R and one incoming from R. |

In the third and fourth rows even X’s receipt dates and initial and final holdings agree. Accounting for direct funding, or reading its total issue count, distinguishes the two histories. In the last row the single new grant increases X’s holding by one. Net traffic is zero. X issued once and its opening ready door faced R. Those two facts and the net counts recover the return through R even after its individual ticket is hidden. All 48 intervals between comparable cuts agree with the withheld tickets using either balance measurement. Both circulations and both physical collars agree.

The [independent readings at L and T](https://github.com/FloatingPragma/observer-patch-holography/blob/729a491f0dbf85ab6dbd28e9b0be0cb7b2112694/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/central/optical_product/catch/README.md) give the same value, 3, for a catch and for direct funding of X on the matched stopped flight. On the illuminated frame the directional counter above recovers the D arrival. On the [direct X control](CATCH_FIELD.md#recognizing-a-paid-arrival) it reads zero incoming. This distinguishes a common downstream response from evidence for how the work reached X.

This yields a directional arrival counter for work on ordinary level-indexed repair. For the [regional charge experiment](SPLIT.md), it can account for work admitted by the probe and for work returning through the same outlet. A single counted arrival can still carry an unresolved combination of electric charges. A comparison of relative electric phase or recoil on this same catch is needed to identify the excitation that supplied the work.
