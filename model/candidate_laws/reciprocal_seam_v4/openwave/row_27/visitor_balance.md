# A balanced exterior for each charged visitor

**2a · All twelve visitor sites admit a local, frozen charge balance.** Switching the visitor from a colour to a lower preserves both the stock inventory and the sum of squared exterior readings. The two-visitor trials at 24 and 35 use two disjoint copies of this construction.

[Construction](visitor_balance.py) · [Names, paths and fluxes](visitor_balance.json) · [Checks](test_visitor_balance.py) · [Two-visitor measurement](colour_registration.md)

Use the same [Level 202 r13952 extract](guide_scale.md), release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. The archive supplies enrollment, home names and priorities. This is a fresh preparation. Keep the six neutral sites, activate the chosen side contacts, and set **all active fluxes to zero at release**.

For each entry the receipt gives four mutually disjoint paths of four holders avoiding the six neutral sites. Each visits one guest, at index \(k=0\) or \(1\) counting from zero. Put three colours and one lower on that path. To put a colour at the guest put the lower at \(3-k\). To put a lower there move it to \(k\) by successive [booked exchanges](../../../reciprocal_seam/electric.py) before release. Along the listed path the flux on each edge is the sum of the charges up to that edge, in thirds. Thus each holder's outward sum is its charge. Set all other exterior readings zero, with unused sites vacant.

| Guest index | Colour launch | Lower launch | Sum of squares |
|---|---|---|---:|
| 0 | 1, 2, 3 | −3, −2, −1 | 14 |
| 1 | 1, 2, −1 | 1, −2, −1 | 6 |

Index 1 occurs at branch 3 on 1544 and 21352. Four charged sites are minimal for a separately balanced component of singles containing one visitor, since \(+1\) and \(−3\) must sum to zero. Different components could share compensators if independent preparation were dropped.

During the [free trial](../../SPEC.md) the guest can move. Freeze the three path links and their three other holders. Only the guide and chosen spokes evolve. Outward sums stay correct since each transfer changes charge and outward flux equally. The checks verify the sums for every reachable word in the 24 single-visitor and six double-visitor preparations. A retained exterior electric phase is common within each trial. Equal initial prices do not equate preparation work or provide coherence between distinct trials.

**Control.** An interior neutral parent at 2 through 5 already uses all three gateways when its spoke is active. With initial guide readings zero and spoke reading \(f\), the parent has outward sum \(f\). No more distant parked stock can cancel it there. No independent static charge can share that single-stock site in the tested release. The [conservation rule](../../../reciprocal_seam/SPEC.md#electric-seams) still preserves the initial mismatch for a driven \(f=\pm3\) comparison. Absolute Gauss balance would require changing another incident reading or the preparation. This distinction applies in particular to reusing the archived −3 at parent 3 of 1235 with a neutral parent.
