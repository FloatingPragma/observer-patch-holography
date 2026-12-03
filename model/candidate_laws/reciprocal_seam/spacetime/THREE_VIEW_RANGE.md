# A held third bearing on the Level 202 six-cycle

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../coupled/ELECTRIC_READERS.md)

On footprint **4290827250**, three observers agree on the prepared load of the same named origin. Their native records do not distinguish the two physical placements of the six-cycle. At the held observer both placements predict the **same range** in the shared unit-seam hypothesis, but place the tag at **0° or 18°** above the plane of that observer's own two enrolled loop directions. An independently calibrated target-bearing component normal to that plane would distinguish these alternatives without a propagation-time assumption. [Executable comparison](three_view_range.py) · [Data](three_view_range.json) · [Six-cycle placements](../observer_tests/photon/FLIGHT_BASELINE_TEST.md)

## What the three native observers record

The origin is the formed-pair source `1430275750`. Its archived original prepared load is 2, and the primary record identifies `1430275929` as its formed partner. The native relay forwards that sealed origin record. It does not establish that an excitation has arrived or persisted at a physical position. We verified the six reciprocal enrollment and mouth pairs, replayed the one-origin rule through the full three-step causal neighborhood, and independently reversed sender dispatch within each round. All 16 first receipts agree in both executions.

| View | Offset | First version | Selected slot and mouth | Equally early slots | Material receipt from tag |
| --- | ---: | ---: | --- | --- | --- |
| A | `1430275922` | 3 | 0, 10 | 0 and 2 | None |
| B | `1430275934` | 2 | 2, 0 | 2 | None |
| C, held | `1430275745` | 2 | 0, 0 | 0 | None |

At A two seams carry the same fact in the same version. The native smallest-slot rule selects one. Therefore the public selected seam cannot be read as a unique detected direction. Each viewer's three terminal receiving positions are empty. C's own terminal chart and clock belong to a different booked observer, `1430275747`. [Native one-origin relay](../level202_observer.cpp) · [Original material comparison](../observer_tests/photon/NATIVE_FLIGHT_TIMING.md)

There is a finite obstruction to creating an independent frame survey by joining the recorded terminal charts. The scheduling rule sends each terminal probe along a sibling seam within one four-child parent, then grants at most one source to that parent's central child. In one release the acquired chart edges therefore form a matching. Every connected component has at most two observers, even if each edge were granted a reliable physical pose interpretation. We checked all 16 owners in the target's and three viewers' parents. Three chart comparisons passed and none joined two of the viewers. This obstruction concerns the released terminal chart instrument. Another observation channel could supply the missing relative frames. [Sibling and terminal-grant rule](../coupled/coupled_run.cpp#L176)

## What a surveyed control can distinguish

Set a supplied control triangle from A and its two incident observers, B and C. Both arrangements have the same triangle. They also give both B and C the same target range of $\sqrt{2+2/\sqrt5}\simeq1.70130$ unit seams. A's range is 1.97343 in the alternating-height placement and 1.89443 in the folded placement. These are conditional geometric predictions from six unit seams and the local port angles. Neither physical seam lengths nor receiver poses are measured by the relay.

In each of four control panels, we fitted the target from A and B's independently acquired bearing counts and the surveyed baseline, then predicted C before opening its counts. We used two separate triangulation methods, least-squares line projection and the midpoint of the closest two ray points. They agree within $10^{-12}$ control length units. We included both reflections across the control triangle to avoid treating a supplied handedness as an observed fact. All four withheld bearing predictions agree within 0.54°, and the nearest rival bearing is at least 18.69° away in each control. The intervals use a simultaneous 99% count bound under the supplied independent indicator model and fixed surveyed references. [Stationary-tag apparatus](STATIONARY_TAG.md)

The shorter discriminator uses only C. Set its normal head by its local loop neighbors `1430275922` and `1430275756`, independently of the target. Read the magnitude of that head's signed response divided by the first same-target radial response, and take its arcsine to obtain unsigned elevation. The alternating-height controls enclose 18°, within the combined span 17.39°–18.66°. The folded controls enclose 0°, within 0°–0.46°. Both mirrors pass. The native comparison that would transfer this result is a **target-dependent bearing normal to C's independently surveyed local seam plane**. A bound below 9° on the combined bearing and local-plane error would separate the two predicted levels. A change in the angular readout has to follow the same target, not a choice of replay route, lamp or display. The added passive junction separates channel labels under known conditions, and the switched optical ruler fails its straight screen-chord test. Neither supplies the native normal component. Passive orientation control (recorded LDC path `science/PASSIVE_MIRROR_PORTS.md`) · Switched ruler control (recorded LDC path `science/SWITCHED_LIGHT_TICK_RULER.md`)

From the RER checkout, use the authenticated Level 202 material folder and native mouth table.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.three_view_range "$MATERIAL" "$PORTS" --verify
```
