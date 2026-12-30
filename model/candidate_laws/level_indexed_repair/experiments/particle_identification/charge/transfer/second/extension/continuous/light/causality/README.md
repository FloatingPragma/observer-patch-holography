# What would it cost Y to learn which circulation was sent?

**If only Y funds the inquiry after the [unmarked pulse](../README.md) clears, fewer than 2,535 extra grants or fewer than 6,433,919 additional payments cannot reveal the circulation.** The counts bound the cost of reaching the first place where the two guides could respond differently. A reply would still have to reach Y. The bound holds on the specified sparse preparation and allows adaptive choices based on local receipts and purchases.

[Exact checker](check.py) · [Native verification](native.py) · [Paired pulse books](../books.json.gz) · [Source calibrations](../../../../../../../photon/field_release/README.md)

## 2a · Where can anyone distinguish the launches?

Keep the donor, initial fill, approach and detector fixed. Change the sense at 1940's source apparatus. Compare all 14 pairs of long shots. Exactly six stations have different compact books, all at the source. Observer 2037 can already tell by its incoming slot. All holdings agree after clearance. The paid door tests and subsequent issue counts leave only **2035 and 2038** with different ready doors. The six earlier [charged-target pairs](../../../../../../../photon/charged_target/README.md) have the same two sets of differences through the first target issue.

On both widths of the catch apparatus, the service check finds no marks, pair pages or clock reports in either final bank. Reporters 0 and 7 never received. The negative launch needed two additional service halves. The [native service](../../../../../../../../../service.c) uses the parity of this counter to choose the issuing lane, so both resume on the same lane. Both have completed two idle halves. No controller is given a scheduler count, a deadline in simulator time or the source records.

## 2b · Exact shortest working distances

| Observer | To the nearest different book | To the nearest different ready door |
|---|---:|---:|
| Y = 32674307 | 5,160 | 5,161 |
| 32674328 | 5,159 | 5,160 |
| 33360900 | 5,165 | 5,166 |
| 33360898 | 5,163 | 5,164 |
| Earlier target 32676884 | 5,155 | 5,156 |

On the five root faces meeting vertex 0, take integer coordinates from that vertex. Put $r=2(x+y)+d$ at the lower corner $(x,y)$ of a unit triangle, with $d=0$ for up and $d=1$ for down. A contact within a face changes $r$ by one and preserves lane plus $d$ modulo two. Crossing a radial seam keeps $r$ and reverses that parity. These endpoints lie on face zero with opposite parities. Leaving the five faces requires first reaching their outer rim at $2(2^{202}-1)$.

Any shorter path therefore makes an odd closed walk among the five faces. It must cross at least five seams. After cancelling backtracks it winds at least once. In the original walk there are at least four passages through a face between its two different radial seams. Each such passage from $(0,a)$ to $(b,0)$ takes at least $2\max(a,b)$ contacts, since each two steps between up triangles change either coordinate by at most one. The first such passage covers at least its entry radius, and the last covers at least its exit radius. Including the initial and final stretches gives at least the sum of the two endpoint radii in interior contacts, plus five seam contacts. The argument also holds at a zero-radius corner. The checker matches this bound with actual reciprocal working paths through registers 0 and 1, using 2037 at radius 39 and 2038 at 40. These are contact distances. They assign no propagation times.

## 1 and 2a · Why an adaptive local inquiry still needs funding

Use the recorded clearance. Extend the preparation by vacancies outside the instrument. Only ordinary positive grants and repair payments are allowed. Every worker follows ordinary service. Grant only at the stated purchasing stations. Allow adaptive tests on copies of paid prefixes. Match the grants at the same service opportunities while the purchasing observers’ local records agree. Each tested branch includes the cost of its prefix.

Until a changed ready door pays, every issue and receipt is forced alike by the matched stocks, doors and service permissions. The law does not forward an old journal on payment. Its two reporting stations start alike. The differing historical credits at other stations cannot make a fresh payment depend on those credits. A distinguishing inquiry must therefore bring an excess to one of the two differing doors. This necessity does not require the controller to know where that door is.

For each odd $k$ from 45 through 5,111, take the two layers with radii $k,k+1$. Each layer has exactly one resident after the shot. In **every** pair at least one layer's resident next pays into a vacancy or a collector in that pair. The checker uses the physical next door after the recorded issue. It chooses the lower layer 1,294 times and the upper 1,240 times.

A path carrying new work inward must pay from each such layer. Either an initially vacant payer first retained a unit, or the layer's original resident issued and its first destination took one. If that destination was already filled by another inquiry payment, the expense was already incurred. A worker always keeps its last unit. Thus each disjoint pair permanently takes at least one additional unit. Reaching the differing door still needs an excess beyond these 2,534 units.

For payment counting, keep each resident in place and trace each extra unit forward through paid tickets, stopping at a new resident or collection. This is a counting convention and requires no observable identity of the units. No ticket is spent on two paths. A unit spent in pair $k$ from radius at least $R$ requires at least $R-k-1$ payments. The remaining path to a different door takes at least $R+5+40$ for the face-zero catch stations. Thus

$$
\sum_{k=45,47,\ldots,5111}(R-k-1)+R+45
$$

gives **6,433,919** at Y ($R=5116$), or **6,431,384** allowing any of the 31 distinct stations on the catch price panel, including Y and the three detectors, to fund it ($R=5115$). These are necessary costs only. The earlier target used a different surrounding stock preparation. Only the geometric comparison above carries over.

### The cost of a reply

If Y alone buys the inquiry and reads its compact book, **at least one of the two trials must pay 6,439,080 times** for the answers to differ. Keep the same intake priorities and matched opportunities above. Align service halves, padding idle ones for the comparison. No observer reads a stop signal or an external clock. With fixed priorities, if all earlier incoming counts by neighbour agree at Y, then its issues and book agree too. At the first different intake choose a neighbour and the trial in which that neighbour has paid Y more often by that visit. This works even if the total receipts tie.

At a worker with the same starting door, each customer's count is nondecreasing in total issues. At an issuing visit with cumulative receipts $C$, grants $G$, starting stock $s$ and previous total issues $D$, the new total is

$$
\min(D+3,\max(0,s+G+C-1)).
$$

Strictly more issues therefore require either an earlier strict difference in issues or strictly more cumulative receipts. Following the first case backwards must eventually reach the second. Some incoming contact then has strictly more payments in that same trial at that earlier cutoff, even if the totals later equalize. Trace this strict inequality backwards to a different starting door. Every contact traced carries a payment in the chosen trial after the shared prefix. These payments are distinct since the visits strictly decrease. The path back to Y costs at least another 5,161 payments. This bound does not require a reply to be possible.

A [concurrent reference](../comparison/README.md) already distinguishes the original routes before clearance. A separate purchase near the source, extra occupied routes, a controller that consults distant books or a previously installed [route mark](../../../../../../../photon/charged_target/MARK.md) changes the question. The marked target already detects the source path. None of the bounds excludes other preparations or identifies physical polarization.

Run `python3 -IBS check.py` on the committed records. Run `python3 -IB native.py` in the native environment to verify all fourteen pairs at both widths.
