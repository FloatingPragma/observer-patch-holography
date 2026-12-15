# Counting halfway changes the return

**2a · Observer measurements.** GHI starts with three singleton flags. If observers count again halfway, the probability of ending with three is exactly \(17/64\), for every preparation in the tested inventory. BFA gives \(9/32\). Omit that middle measurement and both returns can change even between preparations whose unprobed end triples agree at every stop.

[Exact rates](full_counter.json) · [Calculation](full_counter.py) · [All input columns](test_full_counter.py) · [Local flag comparison](flag_history.md)

Use the [nine-holder registration](nested_screen.md), Level 202 radius 3000, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. This simulated follow-up supplies the steady copies, common [class axis](class_screen.md) and joint count detector. Each end on separate copies counts the holders matching one designated colour. Project onto the **total** \(N\), preserving coherence within each answer. Retain the initial frequency of \(N_0=3\) and condition the table below on that trigger. No resets.

Mark 0 before DG. Count continuing records including waits. Each five-write sweep has DG, GH, GI with BC, CD with BF, DE with AB. The middle and final stops are 5 and 10. Only DG changes the GHI count, at 1 and 6. Only BC changes the BFA count, at 3 and 8. Other turns commute with the respective count, so the two readings can equivalently follow these crossings immediately.

| End | Joint probabilities for \((N_5,N_{10})=(3,3),(3,2),(2,3),(2,2),(2,1)\) | Final full if middle recorded |
|---|---|---|
| GHI | \((16,16,1,22,9)/64\) | \(17/64\) |
| BFA | \((8,8,1,12,3)/32\) | \(9/32\) |

The three singleton colours start inside. The other six slots contain three of each remaining colour. The first crossing has equal probabilities of exchanging and staying, since those branches have different counts. Staying leaves the second crossing the same choice. Exchanging puts the only internal exception at G or B and the only external singleton at D or C. Before the next crossing, two internal turns give probability \(1/4\) to retain the exception at the crossing site. The outside has \(m=2\) such turns CD, DE for GHI and \(m=1\) turn CD for BFA, giving \(y=2^{-m}\). Each displaced exception has no route back before the crossing. The stay probabilities multiply even for entangled inputs because each acts as a scalar effect on its initial support. Both must stay and then exchange for a full return, giving \(y/16\) jointly with middle count two. Both must leave and then exchange for final count one, giving \(3(1-y)/16\).

## What the omitted count sees

Write \(T_e=aI+bS_e\) with swap \(S_e,\ a=(1-i)/2,\ b=ia\). Evaluate exterior expectations after the trigger and a turn BC for GHI or DG for BFA. BC commutes past the first DG. Cancel turns common to the returning alternatives, commuting disjoint turns as needed. The two full-return amplitudes are \(a^2 V\) and \(b^2a^{m+2}I\), where \(V=T_{DE}T_{CD}\) or \(T_{CD}\), respectively. The second path exchanges twice with all intervening exceptions retained. Their interference adds
\[
 -\tfrac12\operatorname{Re}[\bar a^{m+2}\langle V\rangle]
 =\begin{cases}
 \operatorname{Re}\langle T_{DE}T_{CD}\rangle/8 &\text{GHI},\\
 \langle S_{CD}\rangle/8 &\text{BFA}.
 \end{cases}
\]
It subtracts the same amount from final count two. Discarding an already recorded middle answer leaves the monitored table. A control applying the [single-ray sign](../row_27/singlet_tag.md) at each inside holder between sweeps instead multiplies the two branches by opposite signs \((-1)^{N_5}\) and reverses the correction. Allow extra pulse bookings with the release held for this control, outside the ten writes. The integer test covers both signs on all 20 trigger words and their coherences.

| Unmonitored conditional return | GHI low → high | BFA low → high |
|---|---|---|
| [First cosine](nested_screen.md), \(t=\pm1/8\) | .338207 → .336057 | .349826 → .349077 |
| [Fixed ends](singlet_modes.md#held-controls-on-the-calibration), \(t=\pm1/16\) | .337112 → .337163 | .349434 → .349476 |

The second drive uses \((1888025,-41045072,0,6373376)\) divided by its absolute sum. Its trigger stays \(1/27\). The **joint** high-minus-low probabilities of starting and ending full change by \(1.8981\) and \(1.5514\) parts per million. Absolute errors below \(0.75\) parts per million per joint probability would resolve both signs. This is a required precision. The calculation predicts probabilities and uses no archived frequency sample.

**2b · Calibration limit.** In the fixed-ends control both end class entropies stay unchanged. The unmonitored return depends on exterior correlations, while the monitored conditional law misses even the first cosine change. The trigger itself can carry information. Neither conditional law alone calibrates a boundary area, an elapsed flight time or a rate of physical crossings. The result concerns two sweeps, one inventory and the full-trigger arm.

Replay from the repository root with the module model.candidate_laws.reciprocal_seam_v4.openwave.row_26.full_counter.
