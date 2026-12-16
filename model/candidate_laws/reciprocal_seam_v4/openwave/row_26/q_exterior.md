# Which exterior readings are fixed through field write eleven?

**2a · Two disjoint panels can use the same bounded chart.** For the
[Q release](q_release.md), all 72 electric differences through write
11 are independent of how the chart continues outside the recorded
region. This includes three unreported magnetic pulses with arbitrary
amplitudes on the nine specified directions.

[Panel addresses and extension](q_exterior.json) · [Loader](q_exterior.py)
· [Exact support and truncation control](test_q_exterior.py)

Use Level 202 r3000, seed 2026120202, shot 0,
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The archive supplies the wiring. The panel selection comes from the
carrier motion team's single-visit survey. The extract stores its
`rail_snapshot.json` digest and ordered addresses, without needing
the survey file at replay. The two simulated panels have 36 oriented
links each and 62 and 67 distinct holders respectively. The panels share
no holder with each other, the eleven-home guide or the pulse endpoints.
Panel 0 includes 7413→7458. Keep the neutral stock parked there.
Short addresses omit 159717.

Close the material comparison sharply after BC, then AB and CD together.
Count each holder's continuing field writes from the handoff, using
fresh copies for different stops. Compare with AD on the same DE
background. The only electric changes are +4 on AB if B is lower
and −4 on CD if C is lower.
The magnetic contrasts start at zero. Before each of writes 1, 2, 3
allow signed magnetic shifts on GA, AB, BC, DE, EH, P, Q, R, W in that
order. Each shifts the two incident faces with opposite signs in
integrated units. Require no other differential inputs. Common exterior
fields cancel in the linear update.

## Support proof

Count neighbours by crossing a rim link. The nine input directions
touch ten faces, including both sides of AB and CD. The [free update](face_balance.md)
first changes each magnetic reading by the local electric curl,
then changes electric readings by differences of the updated face
values. Thus the first write uses only those ten source faces. Each
further write permits at most one more face crossing. A tap reads a
difference of its incident faces at no extra crossing cost. By write
11 every contributing walk has length at most ten.

The source neighbourhood through six crossings has 329 faces.
The neighbourhood of both sides of every tap through three crossings
has 272, all inside those 329. A walk leaving the chart needs at least
seven crossings from a source to its first omitted face and at least
four from there to a tap. It cannot contribute. This argument uses no
boundary condition and establishes neither absolute readings nor a
physical flight duration.

**Control.** Keep the first 237 faces through five source crossings,
omitting the rest from the update. Both sides of every tap remain.
For BD minus AD without magnetic shifts, every reading agrees through
ten writes. Fourteen change at write eleven. On 6970→6973 the full
answer minus the truncated one is −352/1537671920841 in electric
thirds. This is an exact computation, with no claim of experimental
resolution at that difference.

The loader adds 637 signed neighbour rows to the [545-row chart](surface_metric.md).
All 1,182 were checked against the mounted archive. From the repository
root run `python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_q_exterior.py`
offline. To repeat the bounded archive check, pass the r3000 manifest
path to `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_exterior`.
