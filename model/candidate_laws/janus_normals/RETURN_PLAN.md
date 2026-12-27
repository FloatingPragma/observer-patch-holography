# Can a home predict the reply back to a neighbour through two turns?

**Janus Normals · return service · 1, 2a and 2b.** A follow-up to the [paired comparison](PAIRED.md). Keep the same three contacts, three answers and twelve directions. Change the input of the second comparison only where the last neighbour's first answer comes to this home. The final law remains open.

## What happens at home 0?

On the 80-home chart, home 0 sends its first signed answer $p$ to 4. It must also receive home 8's first answer $v$. These two events can occur in either order. Once it has both, it uses $p$ as reference and $v$ as current input in the paired service. Home 3 receives the fresh signed result $r$. Home 0 takes the new result as current input, retains $p$ and makes the same comparison again. Home 8 receives $t$ together with the ordinary prefix. Keep the two new answers out of the predictor. Disclose the intermediate answer only for the first-step score. Home 8 can check the return using its own first answer and the first page in the prefix, masking the second. Its check is retrospective. The author can form the prediction before answering.

Apply the rule whenever the reciprocal slots are last and first. Else use the existing paired service. No home waits for an incoming record before its first answer. Record every receipt and check full settlement independently. The fixed contacts are supplied. Choose a disjoint sample for the statistics by taking eligible receivers in increasing address order and skipping a pair if either endpoint has already entered. Do not select by later records. This gives seven pairs on 20 homes and 24 on 80.

## What the two steps predict

Keep oblique incoming pairs only. Use $g=1/\sqrt5$, $s=2g$, $e=(v-(p\cdot v)p)/s$ and $f=(v\times p)/s$. For each of $r,t$ take three bounded projections on $\operatorname{sign}(p\cdot v)p,e,f$. For the [same coefficient](PAIRED.md) $c=\tan(\pi/5)$ and hand $h$ the predicted means are
$$
 (g,s/2,hsc)/3,\qquad
 (g,s(1/4-h^2c^2),hsc)/9 .
$$
The second $e$ component changes sign for either turning service. Compare with a pure relay of the first measurement through the ordinary reset, which gives $(g,s/2,hsc)/9$. A fresh answer blind to the incoming direction gives zero transverse components if it depends only on the first answer and the acute or obtuse class. Check the fair control separately.

As an extra prediction use the first-step average on 20 homes to forecast the second on 80. Divide the two small-screen transverse means by $s$ to obtain the real and imaginary parts of the complex one-step multiplier including the measurement. Square it and multiply by $s$. Use the rectangle of simultaneous intervals below to bound the two components by interval arithmetic. This is a calibrated comparison. Do not retune on the second screen.

## Release and rejection

For levels zero and one take 1,024 and 2,048 independent ordinary seeds per hand respectively starting at $49800000+10000L+2500j$, for $j=0,1,2$ in positive, negative, fair order. Verify all settled books and digests against Python in three ready orders selected by seed. Check both endpoints receive the same complete collection. Report every mismatch. Keep one copy per selected pair. No simulator state or timestamp enters the scores.

For the 36 means use two-sided simultaneous Hoeffding half-widths $\sqrt{2\log(1440)/n}$ at 95 percent under ideal independent preparations. A missed interval rejects that projection. Report the strength of the sign change, all ties with the rivals and any missed forecast using the smaller chart. A successful prediction tests composition through a measurement on one reference. It supplies neither an undisturbed free turn nor elapsed proper time.
