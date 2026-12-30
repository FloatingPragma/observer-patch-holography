# The held pulse on a complete Level 202 sphere

**Observer 62737 reads +1 on its sixth clock receipt and −1 on its seventh on every complete Level 202 sphere with the tested local opening and release.** Waiting for one payment from 65183 at the source shifts those readings to ticks seven and eight. The source paths span two contacts. Both single-path controls and the blank stay at zero on all three instruments through tick nine. All these predictions hold for arbitrary legal opening data outside the 44-contact prepared region under the same local service and with no subsequent intervention. [Measured detector and controls](../README.md) · [Native prefixes and closing layers](layers.json.gz) · [Finite comparison](read.py)

The detector’s clock counts actual receipts from 63112. Its next issue closes the intake. The ordinary service layers below measure how far information could have reached that issue. They supply no elapsed time to the observer.

| Last signed lobe at 62737 | Clock tick | Service layer when the intake closes | Sufficient initial radius about source 65180 |
| --- | ---: | ---: | ---: |
| Coincidence pulse | 7 | 26 | 36 |
| Coincidence, delayed | 8 | 30 | 40 |
| Two-tick train | 8 | 30 | 40 |
| Two-tick train, delayed | 9 | 34 | 44 |
| Four-tick train | 10 | 38 | 48 |
| Four-tick train, delayed | 11 | 42 | 52 |

The nearer observers need less support. For the delayed coincidence, 64157’s trough closes on layer 14 with sufficient radius 18. For 62751 the corresponding numbers are 22 and 28. All three ninth-tick prefixes fit inside radius 44. The direct four-tick train’s second positive peak at 62737 also fits this region. To certify its later troughs, keep the originally quiet registers in the indicated additional part of the initial neighbourhood. The table gives sufficient radii. It does not assert that every entry in each neighbourhood affects the signed result.

## Why this transfers

1. In one ordinary layer the sending lane issues according to each sender's own holdings, first door and marks. Each recipient takes just the tickets from its three physical neighbours, in its local priority order. Thus a local state and its journal after one layer depend only on its prior state and its neighbours’ prior states. Two successive empty layers are quiescence and can be extended by empty steps. [Executable service](../../../../../service.c)
2. Induction gives equality after $n$ layers whenever the initial data agree within $n$ contacts. A **closing issue** on layer $C$ only reads the sender’s own state after $C-1$ layers. Its whole book through that issue therefore needs at most $C-1$ contacts of initial data. For the three payers, their entire books through the preceding sending layer need at most $C-2$ contacts centred on each payer. All three neighbourhoods fit inside the receiver's bound. This induction and the final-issue implication are checked in Lean. [Cone theorem](Cone.lean)
3. The mounted preparation is a finite local exception. On the delayed arms the source’s first side-1 receipt arrives during layer four. Match that receipt and the stocks, doors and marks at both ends of every mounted payment by matching their initial four-contact neighbourhoods. The same local commands then reproduce every recorded preparation ticket. Outside their endpoints they change nothing. Together these source guards fit within radius 11 even for the longer train. Before and after the preparation, the ordinary one-neighbour induction applies.
4. We matched **9,578 physical register rows** through radius 56 against the recursive neighbour rule on the complete Level 202 sphere. The check includes each reciprocal door, active collector rule, priority slot, opening stock, first door and source mask. It retains real collector holes. Past radius 44 the reference opening uses one resident, first door zero and no source mark at each working register. The full-sphere conclusion fixes the data only in the support needed for the particular reading and uses matching local books at release. [Geometry check](geometry.py) · [Recorded native comparison](geometry.json)

The independent reader matched **930 scored receiver prefixes**, each with all three payers’ prefixes, to the earlier native archive. For **850**, their sufficient support fits inside radius 44. For the entire set, including late readings on all controls, radius 54 suffices. This proves the specified readings on a complete sphere carrying this preparation. It leaves the occurrence rate of the preparation on an ordinary sphere open.

**Exterior control.** In twelve further exposures we gave every working exterior register in the larger window four units, changed its first door and attached a source mark. The three detectors recorded real exterior marks. The first such receipt at 62737 was on layer 37, after the protected ninth-tick issue on layer 34. The other detectors first received exterior marks on layers 45 and 41 respectively. Later words can therefore depend on the exterior even where the reduced signed reading agrees. The [15- and 25-contact controls](../README.md#preparation-extent-and-reproduction) also show an actual change in the signed pulse when the prepared interior is shortened.

Run `python3 -IBS read.py` to check the measured prefixes and their full-sphere support. Run `python3 -B acquire.py` for the 42 native histories and `python3 -B geometry.py --native` for the hardware comparison. The standalone proof checks with `lean +leanprover/lean4:v4.29.1 Cone.lean`.
