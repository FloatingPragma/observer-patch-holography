# A two-mirror timing check on one clock

**H sees the return via V and P at the same write as the return via P alone.** If these were exact reciprocal shortest travel times, V would have to lie straight between H and P. A separate port comparison at V predicts a corner. Changing only P's listening port resolves the discrepancy in arrival order.

[Exact replay](angular_triangle.py) · [Return records](angular_triangle.json) · [Timing, direction and rounding controls](test_angular_triangle.py)

## 2a · What H records

Use the [registered fork](fork_light.md), Level 202 radius 3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The port registration is archived. The launches, mirrors, timing convention and comparisons below are simulated follow-ups.

| Aperture | Holder | Opposite holder |
|---|---:|---:|
| H8 | 1549354375 | V 1549354372 |
| V3 | 1549354372 | 1549365832 |
| P8 | 1549354416 | 1549354392 |
| P2 control | 1549354416 | V 1549354372 |

Use one free field step per continuing local write, including waits. H sends opposite unit fluxes through H8 on fresh copies and takes half the difference of electric readings at H8. Follow the [mirror protocol](aperture_clock.md). Subtract mirror off from positive gain for a single return. For both mirrors, average over their four unit sign choices with the product of the two signs as weight. The first nonzero results are

| Setting | Via V | Via P | Via both |
|---|---:|---:|---:|
| V3, P8 | 2, 1/36 | 4, 1/2916 | 4, −1/486 |
| V buffers one extra write | 3, 1/36 | 4, 1/2916 | 5, −1/486 |
| V3, P2 | 2, 1/36 | 2, 1/9 | 3, −1/27 |

In the signed face basis the three apertures are U−C, U−X, X−Y. Neighbouring apertures share one face. The first reciprocal transfers HV, VP are 1/6, −1/3 at one. HP vanishes at one and equals 1/54 at two. Each first single return squares one coefficient. The mixed one adds the two products around the loop. Extra turns need extra writes. Thus only the closed one- and two-step transfers enter the table. P2 uses C−X and sees H at one. Absolute errors below .00015 per normalized contrast suffice with a .00017 threshold. This is a resolution requirement.

## 2b · Can these writes and bearings describe the same paths?

Assume positive stationary reciprocal optical distances d, additive times, fixed nonnegative waits w per mirror and the same launch and detection delay for H in both trials. Each leading response must realize the shortest legs without cancellations. For the first row, H's two onset marks coincide, so
\[
  0 = t_{\rm both}-t_{\rm P}
    =d_{HV}+d_{VP}-d_{HP}+w_V
\]
in common time units. P's turn time cancels. The triangle inequality forces equality and zero wait at V. In a smooth optical metric, a shortest path joining the two legs has no corner there. This test needs no clock alignment with P or V.

As a separate direction hypothesis use the slow signed [port comparison](../row_26/triangle_area.md). At V the outgoing **links** to H and P use slots 10 and 1. The difference between passing the corresponding colour filter and its conjugate gives cosine \(-1/\sqrt5\). Identifying those directions with the two outward tangents contradicts the required cosine −1. V3 is the mirror aperture, not either outward link.

With sender delays removed, all three senders' exact single and mixed equations give relative rates 1:1:1 and legs 1,1,2 in H counts. The [earlier calibration](aperture_clock.md) required a strict triangle. Here compare rates at H and P as mirrors, since V gives a zero timing margin. The test solves all nine equations including the buffered control. Free sender offsets can change the lengths as in [the delay study](aperture_delay.md), while the H difference still cancels a common H offset. Conversely if only the final timestamp is rounded up, a flat unit-step triangle with the port angle gives \(d_{HP}=\sqrt{2+2/\sqrt5}=1.70130\ldots\). Both \(2d_{HP}\) and \(2+d_{HP}\) round up to four. The exclusion requires exact marks or independent sub-write timing.

## Keeping the source

H also participates in the [GHI entropy comparison](../row_26/nested_screen.md). Keep that colour release intact on matched copies through each selected stop. With the same exterior, [all colours have equal charge](../row_26/field_survey.md), so no colour contrast enters the field handoff. The table holds on both source arms. A separate control on the [charged release](angular_ports.md) uses the same ports. Launching 3 H8 − 9 V3 gives shifts +1, −1, 0 on GH, GI, HV after one write, with other enrolled tree shifts zero. It therefore implements the same incident setting there and permits the P8 second-write check. That trial replaces C and D by lowers and adds a detector contact. Neither protocol supplies simultaneous free propagation through moving charges. A common physical reading would require independently timed fronts insensitive to listening port, a bearing calibration on those fronts and a demonstrated response to the same entropy change.
