# Does an enclosing mark follow a booked excitation?

Observers can name the two stations whose repair formed a weak pair and check the port at which its active half was subsequently read. To test a spatial signature, we used each reciprocal seam record to walk the faces around the original seam and around the booked receiver. In 1,822 fully covered bookings the original seam bordered a face with nonzero signed circulation and all three receiver face readings were zero. This rules out a universally accompanying nonzero mark for this reader on these preparations. [Per-delivery measurements](transport-topology.csv.gz) · [Counts and native input digests](transport-topology.json)

## A named Level 202 comparison

Component `4290841757` formed at source offset `1430280585` with partner `1430280966`. The incoming port at `1430280587` corroborated a lower corrected outcome on the sender's Z setting. The two forming faces read 0 and −1. At the receiver the three faces read 0, 0 and 0. A separate walk around the **outer perimeter of the three faces at each station** read −1 around the source and 0 around the receiver. Every participant and contour in this example lay inside the reporting core. The numbers are signed counts of the recorded strict repairs. [Witness in replay report](transport-topology.json) · [Face and port conventions](../DATA_DICTIONARY.md)

## What was compared

Each strict seam contributes the signed half-difference of the two reported loads. Each other observed seam contributes zero. The two endpoint receipts must agree under reversal. Starting from a station and outgoing slot, the walker crosses to the peer's reciprocal port and advances one slot in cyclic order. It identifies a face by the minimum native directed-edge key around the closed walk. This allows two observers to tell whether they measured the **same face**. Every counted face closes in five or six steps inside the reporting core. An incomplete face has a blank ID and reading. [Executable and checks](transport_topology.py)

The first comparison uses the two faces of the originating strict seam. The second uses three incident faces at each station. Summing the signed increments along the outer arcs, after omitting the three radial seams, agrees exactly with adding the three individual face readings on every complete station. The counts below are exhaustive within the listed finite preparations. Forty-three receiving collars lack at least one fully covered face. They remain individual entries with missing fields. [Replay report](transport-topology.json)

| Observer comparison | Level 13 shard core | Level 202 slice core |
|---|---:|---:|
| Booked third observer on a complete component | 5,544 | 74,020 |
| All three receiver faces readable | 5,526 | 73,995 |
| Source face nonzero, receiver faces all zero | 102 | 1,720 |
| Receiver nonzero only on faces also bordering the forming seam | 4,404 | 58,217 |
| Source face nonzero and a distinct receiver face has a matching sign | 971 | 13,460 |
| Source face nonzero and distinct nonzero receiver faces have only the opposite sign | 37 | 489 |
| Both forming-face sums zero, complete receiver | 12 | 109 |
| At least one receiver face incomplete | 18 | 25 |

Every distinct nonzero receiver face in the marked-source comparisons lies outside the original complete component. All 1,008 such Level 13 bookings and all 13,949 Level 202 bookings retain individual face IDs. A distinct face can share a sign or even the exact signed magnitude with a source face. The table keeps both comparisons separately. [Per-delivery measurements](transport-topology.csv.gz)

| Outer perimeter at the two stations | Level 13 | Level 202 |
|---|---:|---:|
| Nonzero at source, zero at receiver | 321 | 4,642 |
| Zero at source, nonzero at receiver | 4,169 | 55,699 |
| Nonzero and different | 500 | 6,858 |
| Equal and nonzero | 268 | 3,242 |
| Zero at both | 268 | 3,554 |
| Incomplete | 18 | 25 |

## Finite implication for particle identification

The native program settles its primary comparisons before terminal acquisition. Settlement writes the three directed repair receipts at per-station offsets 4, 5 and 6. The terminal operation writes detector and booking records at offsets 22 through 47. On the same settled preparation, booking or withholding the terminal delivery therefore gives identical readings for **every fixed enclosing test computed solely from the original repair receipts**. The Lean proof allows arbitrary intervention on the entire terminal range. Its conclusion covers functions of arbitrary collections of these receipts. Spatial agreement at two adjacent stations cannot certify that the arriving stock induced the measured mark. [Registered writer and order of operations](../../../../coupled/coupled_run.cpp) · [Machine-checked finite implication](settled_contours.lean)

A second finite result applies to the signed perimeter around each complete footprint. Every marked seam contributes an equal and opposite increment on its adjacent faces. Completeness puts either both of those faces inside the region or both outside. The net outer sum then vanishes on every complete component. This discharges the zero-perimeter conclusion for the archived complete footprints. A source-specific nonzero net charge would require another enclosing observable. [Finite cancellation theorem](../component_boundary.lean) · [Empirical completeness and incidence checks](../signed_shapes.py)

A discriminating next experiment needs a contour whose possible readings can change when the named stock crosses. On a small registered route, fix two nested enclosing contours and independently record the source, its original partner and the incoming delivery. Compare both contours before and after the crossing against the same preparation with a bypass or withheld booking. The candidate invariant must give a source-specific result on the two deformations, change with passage across the boundary, and remain absent on the control. A theorem that derives those readings from an already measured response can discharge the same premise on its stated domain. The existing paired detector assay establishes internal singlet correlations on named preparations. Its observer menu does not include this enclosing measurement. [Paired detector controls](../inverse-transport.json) · [Existing small preparations](../../../../OBSERVED_EXCITATIONS.md)

## Which excitation records are individually covered?

Each footprint is a complete connected cluster of strict seam marks in the dual face graph. One seam has two reporting stations with corroborating reciprocal original-partner records. The inventory joins every complete seam to its terminal disposition and separately lists all remaining formed-half stations in the reporting cores. It checks equality of the **sets of native station addresses**, including disjointness. The counts in this section describe records on the screen. They do not give a number of distinct continuum particles. [Per-seam terminal dispositions](seam-dispositions.csv.gz) · [Supplemental formed-half stations](unlinked-formed-halves.csv.gz) · [Inventory checks](formed-inventory.json)

| Coverage | Level 13 | Level 202 |
|---|---:|---:|
| Reporting stations | 1,024,144 | 13,504,501 |
| Complete footprints | 39,823 | 528,330 |
| Strict seams in those footprints | 43,540 | 576,998 |
| Distinct formed-half stations on complete seams | 87,080 | 1,153,996 |
| Formed-half stations outside the complete-footprint table | 457 | 1,864 |
| All reporting stations recording a formed half | 87,537 | 1,155,860 |
| Boundary-truncated footprint groups in the published census | 177 | 555 |
| Booked to original partner, both stations in core | 6,924 | 90,788 |
| Booked to a third station, all participants in core | 5,574 | 74,107 |
| Of these, third bookings with an incomplete forming footprint | 30 | 87 |
| Booked from a core source with an exterior participant | 12 | 71 |
| Prepared Choi reference stocks recorded | 731,656 | 9,647,286 |
| Prepared Choi acquisitions with both stations in core | 173,011 | 2,272,640 |

Observers also walked the local contours at all 117 third bookings whose forming footprint touches the edge of coverage. Of the 30 on Level 13, all lack a complete five-face comparison. Of the 87 on Level 202, 84 lack one. In the remaining three, all nonzero receiver faces are the very faces already bordering the birth seam. Including these bookings gives 79,681 distinct-third comparisons across both reporting cores, with 79,524 complete sets of five faces. [Supplemental face walks](supplemental-third-contours.csv.gz) · [Counts and reproduction](formed-inventory.json)

Held reference stocks originate in the preparation. Their acquisitions supply control measurements and have no associated strict forming seam. The Level 13 catalogue covers the first archived ordinal shard with eight exterior rings trimmed; the full native sphere has 1,342,177,280 stations. Level 202 covers the archived radius-3,000 reporting core inside a 96-ring halo. Fields reconstructed on another observer menu, preparations outside these regions, and later crossings require their own measurement linkage. [Native payload and terminal-status definitions](../../../../coupled/row_schema.json) · [Full Level 13 run](../../../../runs/level13-observer0.json) · [Level 202 slice receipt](../../../../runs/level202-r3000/level202-central.json)

## Reproduction

Run both modules from the reverse-engineering-reality checkout, supplying the two input-cache directories. The topology replay runs first because the inventory checks itself against its measurement totals.

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.transport_topology --level13-cache /path/to/l13 --level202-cache /path/to/l202 --verify
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.formed_inventory --level13-cache /path/to/l13 --level202-cache /path/to/l202 --verify
cd Lean
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/particle_catalogue/settled_contours.lean
```
