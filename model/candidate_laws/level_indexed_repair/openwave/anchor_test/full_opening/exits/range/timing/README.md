# The same clock report can arrive fresh or already waiting

**2a and 2b · OW-03, opening 1744.** At 18, the same local comparison of two receipts covers an echo of two payments or eighteen. At 31 the observers can tell whether a mark from 0 was already there at the first handoff. This order survives unknown positive waits. It constrains timing if the two gaps at 18 have equal duration. If the local comparison always prices the gap the same way, a model assigning each ordered turn a fixed duration needs at least a **17-fold spread**. The bound is attainable on the four flights below.

[Replay](read.py) · [Probe](../../TWO.md) · [Two signals](../../switch/README.md) · [Closing flight](../../switch/BLIND.md) · [Carried marks](../../switch/RELAY.md) · [Earlier bounds](../../free_clock/BOUNDS.md)

## Ask 31 when the mark was known

Use the original probe from 26 after preparing 34 then 37. On another copy use the signal from 26 after the paid warm-up. At each completed intake, 18 can read its own credit and the latest credits of 0 and 11. Compare two consecutive receipts. In both trials 18 hears from 11, pays 31, hears from 31 and pays 17. **Every number in the second row is six above the corresponding number in the first.**

| Flight | First triple at 18 | Second triple at 18 | New mark from 0 known at 31 before 31 hears from 18? |
|---|---|---|---|
| Probe | 95, 104, 102 | 96, 105, 102 | No |
| Signal | 101, 110, 108 | 102, 111, 108 | Yes |

Follow the matching issues and receipts. There is only one surplus in flight. At the signal handoff, 31 already holds mark 111 before taking 18's payment and replies directly. In the probe 31 has only 104 at that handoff. The chain is

```
18 → 31 → 36 → 27 → 16 → 5 → 8 → 7 → 8 → 5 → 0 → 5 → 16 → 19 → 16 → 27 → 36 → 31 → 18
```

Here 0 records credit 105 **after** 31 hears from 18. This is an order comparison on delivered records. Earlier history can distinguish these trials. The match at 18 concerns this gap, including both marks, up to a common translation.

Let $X$ be the first handoff receipt at 31, $Y$ the reply received at 18 and $E$ the generation of the new mark at 0. For any strictly increasing elapsed dates on these chains, the age $Y-E$ is **less** than $Y-X$ on the probe and **greater** on the signal. If the gap at 18 and the first passage from 18 to 31 both transfer unchanged, the age must therefore increase on the signal. The equal gap and equal first passage are assumptions. This implication needs no model of waiting at 31. Assuming an equal age instead would force a longer probe interval from $X$ to $Y$.

## What a common gap calibration costs

Use a separate gap table at each worker. Price each within-flight receipt interval by the ending credit modulo three and the two advances in the carried marks, in units fixed across flights. At 18 the comparison survives even adding both local payer and payee names and the two offsets of the earlier marks from 18's own credit. No elapsed duration is assigned to a mark by the law.

Give each consecutive passage $a\to b\to c$ a repeatable positive cost $d(a,b,c)$ from receipt at $b$ to receipt at $c$. The first term $d(11,18,31)$ cancels. Equal gaps at 18 require the single direct cost $d(18,31,18)$ to equal the sum of **17** positive costs on the detour. Thus the largest passage cost divided by the smallest is at least 17.

For $d(a,b,c)=h(a,b)+f(b,c)$ with positive handling and flight, the handling of 18's payment at 31 and the final flight to 18 also cancel. The probe gap then exceeds the signal gap **by more than the whole interval at 36 between its two receipts**. Even unbounded handling of this separated form cannot give equal gaps. To reproduce equality with stable directed flights the wait must depend on more than the incoming link.

## Does the price fit the other flights?

Include the signal from 30 and the final release from 1 in the first round of the blind experiment. These give two controls.

* Observer 13 hears from 2 and 22 with no change in either carried mark. Between those receipts the closing route is 13 → 22 → 13. The probe inserts 22 → 35 → 28 → 35 → 22. The absolute offsets of the two marks differ between runs. Matching the advances alone requires a direct turn costing five terms.
* Observer 16 hears from 5 and 19, returning through 16 → 19 → 16 in the probe, signal from 30 and closing flight. Here the same two turns occur all three times.

Assign 17 to $(18,31,18)$, five to $(13,22,13)$ and one to every other turn. Both priorities give **91 gaps in 86 table entries**. Every repeated entry agrees. A positive flight time of half a unit on every contact leaves positive handling in every case. This is a constructed calibration. The factor 17 concerns single passages, a different quantity from the [spread of one worker's receipt gaps](../../free_clock/BOUNDS.md).

This retrospective check uses first-round settings 1,1,5 for the two signals and 2,1,2 for the blind closing payment after preparing 37 then 34. Exclude all gaps between flights. Run `python3 -IBS read.py` to reconstruct the marks from the signed archives. With the reference dependencies, `python3 -IB read.py --native` also samples them at completed intakes under both traversals and checks the paused books. No additional reports are sent. The ordinary journals do not retain every earlier mark.
