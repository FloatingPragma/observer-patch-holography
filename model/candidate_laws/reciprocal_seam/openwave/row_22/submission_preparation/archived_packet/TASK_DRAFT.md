# Row 22 task draft (gate G1, unfiled)

**Unfiled draft. Local grade Partial. Filing verdict HOLD.** This draft is no upstream task, no registration and no prospective test. Every result below was known when it was written. A later run of these gates is a reproduction of known results (cautions 7.10 and 7.45). [`PREREG_DRAFT.json`](PREREG_DRAFT.json) holds the same terms in machine-readable form, marked unregistered.

## Comparison

On the radius-24 camera of Level 202 run `level202-r7904`, the owners of rows 48006004 and 48006002 record the archived booking of one third into the neutral home. Two matched copies start on the archived primary readings with zero face readings. One copy runs the stored 197-booking program with three forward face updates at $h=1/3$; the other is parked. The observers total the local payments and form the field-contrast budget. On every archived one-contact transfer between a colour and a neutral retained single, the observers compute the stationary infimum and run the stored finite pulse program and its reversal.

## Inputs

The seven receipt copies in [`data/`](data/), with the SHA-256 values in [PIN.md](PIN.md). Supplied: the charge calibration, the stock dictionary, the face chart and step, the commissioned programs, the chamber preparation and the route register ([DESIGN.md](DESIGN.md)). No random seed enters the package replay.

## Gates

| Gate | Pass condition | Rejection |
| --- | --- | --- |
| Camera census at radius 24 | 901 owners, 1,149 enrolled seams, 147 refused seams, 192 faces; 110 booked pairs of retained singles, 49 with zero current; 28 neutral/colour transfers | Any other count |
| Parked copy | contrast budget 1/2 and net payment 1/2 at radii 4, 8, 12, 24 | Any other value |
| Driven copy, radius 24 | contrast budget 284/729, net payment 565/1458, 197 bookings, 3 forward face updates | Any other value |
| Infima | each of 28 stored infima equals the exact stationary minimum; 8 equal 1/2, 20 lie below, least 0.339736, original opening 25615/72102 | A mismatch or a different count |
| Finite programs | each of the twenty budgets lies strictly between its infimum and 1/2; range 217/486 to 530183/1062882; $2U \in \mathbb Z[1/3]$ | A budget outside that range or outside $\mathbb Z[1/3]$ |
| Reversal | all twenty reversed pulses give a budget above 1/2 | Any reversed budget at or below 1/2 |
| Charge-only intervals | the two eight-hop intervals at radius 24 are disjoint | Overlap |
| Colour relabelling | 1,764 checks, 0 failures; work difference 0 on all five paths | Any nonzero difference |
| Material sectors | sector difference in $[0, 3/2]$; separated block {0, 1}; contact block {1/2, 3/2} | Any line outside |

## Controls

The parked copy, the pulse reversal, the two replay integrity mutations of [`headline.py`](headline.py), and the colour-relabelling identity ([CONTROLS.md](CONTROLS.md)). The changed-law control on colour (a planted colour link routed through the readers) does not exist yet. A confirmatory task that could move the row would add it, together with length and energy anchors fixed without this row.

## Command

From the repository root: `python3 -I -B openwave/22/headline.py`. Expected: exit 0 in under 60 seconds and the line `OW-22 headline passed`.
