# Which signal left first?

**N records three issues. The order of the first payments to B and K reverses. Every other station keeps exactly the same book.** At the far end of the ring, station 32674318 hears from 32674317 and then 32674315 in all three cases.

The [experiment](WEIGHED_BURST_PLAN.md) uses level-indexed repair v0.1 on bounded Level 202. The final law remains open. This test of the [travel-time interpretation](WEIGHED_RULER.md) permits dependence on the entire local record. It requires no work ruler.

## 2a · What the receivers compare

Start N (32674335) with four units. Prepare one resident at each of B (32674330), K (32674328) and the next station on each path. Aim their doors to continue towards the common receiver T (32674318). T starts empty. It takes both payments and sends one out of the ring. Leave every other balance zero.

| At N | Payment order at N | B's reply goes to | K's reply goes to | T hears first from |
|---|---|---:|---:|---:|
| Door 0 first | B, 32674332, K | 32674315 | 32674317 | 32674317 |
| Door 1 first | 32674332, K, B | 32674315 | 32674317 | 32674317 |
| Door 2 first | K, B, 32674332 | 32674315 | 32674317 | 32674317 |

The three issues at N occur at the same receipt count. The book orders them. To turn that order into a positive duration needs a clock comparison.

## 2b · A bound with arbitrary local memory

Compare dates in the same units across these preparations. Let s be the proposed launch date at N, τ the transit time to the first receiver and D the delay from that receipt through both subsequent legs to T. Give each arm its own values. For the signed difference g between the two arrival dates at T, B arm first in the subtraction,

    g = (s_B − s_K) + (τ_B − τ_K) + (D_B − D_K).

Suppose identical local preparations and full histories give the same downstream timing. Then both D values and g repeat. If each first contact has a fixed transit time, the launch difference repeats too. Strict launch dates in issue order contradict this. In the first row B leaves at least two issue gaps before K. In the second it leaves at least one gap after K.

More generally, suppose each consecutive launch gap is at least δ. Write Δ for the change between these two rows. Then

    3δ ≤ |Δg| + |ΔD_B| + |ΔD_K| + |Δτ_B| + |Δτ_K|.

Thus at fixed downstream timing, at least one first transit changes by at least 3δ/2. This bound applies even with unequal, directional flight times and unlimited memory of the recorded local history. A delay responding to a remote setting that the receiver never records falls outside that hypothesis.

**Sharpness.** Use arbitrary date units and δ = 2. If the two arms occupy slots j and k numbered from zero, launch slot i at 2i − j − k. Give both arms first receipt date 10. Either first transit then varies over a range of three across the rotations. Choose the same later dates on each copy, preserving the recorded order. For example, each intermediate can pay one unit of time after its receipt. Let the next stations receive at 14 and T receive at 20 and 21 in its recorded order. All delays are positive.

**A second possibility.** Give the three issues one physical departure date while retaining their book order. The same receiving dates then permit fixed flight times. This convention interprets the issues as one batch. Neither construction measures a proper interval.

## 1 · Scope and replay

Rotate each of the 42 measured rings through all six choices of starting vertex. These are 252 placements at 108 distinct stations. Each placement uses three initial doors. The resulting 756 native releases agree outside the sender within each triple. Every payment on a working contact has matching entries. Some unused exits reach native collectors. All source masks are empty, and neither designated reader for the special clock reports participates. Thus there are no pair pages or such reports to distinguish these histories. The comparison concerns this supplied pulse, separate from the free B flight.

Run `python -IBS weighed_burst.py` on the [books](weighed_burst.json.gz). Reacquire with `python -IB weighed_pulses.py --burst` in the native environment. The two neighbourhoods and opposite enumerations give the same records.

Archive SHA-256 `d3f5235e155bd7b8a6566bee55d64c8cf0ae8d6d090ea0c0eb2664db4eb4be19`.
