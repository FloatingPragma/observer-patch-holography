# Can seven shell settings predict the eighth-payment hits?

**Observer 2418 records three early arrivals under one preparation and five under the other.** On the bounded Level 202 panel both preparations give every seven-shell setting the same frequency, and all five receivers on the opposite side record the same counts. A third observer, 1848, receives eight or four hits as predicted from a separate contact calibration. [Earlier free-flight experiment](../ROUTES.md) · [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=eight-shell-preparation)

### Preparation and readings (1, 2a and 2b)

Use the existing [eight-shell flights](../SHELL_PLAN.md) on complete Level 3 and the bounded Level 202 chart. Each working station opens with one unit. One extra grant at the sender initiates the flight. Each shell uses one of three initial doors. On each panel the archive already contains a native run to clearance for each of the 6,561 eight-digit settings, including all misses. An early hit is an arrival at the eighth matched issue and receipt. The comparison counts contact order. It uses no conversion into elapsed time.

For an opening with digits $d_0,\ldots,d_7$, take the following factor at each shell.

| Shell | Door 0 | Door 1 | Door 2 |
|---|---:|---:|---:|
| 0 and 1 | −1 | 0 | +1 |
| 2 through 7 | +1 | −1 | 0 |

Multiply the eight factors to get $h$. In schedule A count the opening $1+h$ times. In B count it $1-h$ times. Each is a finite preparation with 6,561 launches, obtained by reusing complete archived runs with multiplicity zero, one or two. The weights were selected by inspecting both panels’ two original banks. No additional settlements or independent random samples enter these totals.

| Panel and sender | Receivers in order | Schedule A | Schedule B |
|---|---|---|---|
| Level 3, 2302 | 2526, 2498, 2246, 1860, 1886 | 1, 5, 5, 5, 0 | 1, 3, 7, 3, 2 |
| Level 3, opposite bank | 1502, 1492, 1518, 1450, 1470 | 1, 4, 6, 4, 1 | 1, 4, 6, 4, 1 |
| Bounded Level 202, 1338 | 2426, 2422, 2420, 2418, 2414 | 1, 4, 6, 3, 1 | 1, 4, 6, 5, 1 |
| Bounded Level 202, opposite bank | 570, 574, 576, 588, 748 | 1, 4, 6, 4, 1 | 1, 4, 6, 4, 1 |

**Why all seven-shell checks agree.** Fix any seven digits. The three factors at the omitted shell sum to zero. Summing either multiplicity over its digit gives exactly three launches for each fixed assignment. The schedules differ at 256 openings. This is the smallest possible number for any nonzero change preserving every seven-shell table. Every line of the difference table sums to zero. In dimension one a nonzero line needs at least two entries. In each higher dimension there must be at least two nonzero slices along the first coordinate, and each such slice still has zero line sums along its remaining coordinates. Induction gives at least $2^8$ changed entries. Here 128 openings are doubled and 128 omitted in each schedule. The remaining 6,305 keep their original weight.

### A receiver withheld from the preparation choice

The two original banks leave other receivers eight contacts away. Predict all their early arrivals from the [independent contact calibration](../MOVING.md). Every shortest route from the sender visits each shell exactly once. Its outgoing door sequence fixes exactly one full setting. Sum the two multiplicities for those settings separately at each possible destination. Before examining the outside receivers’ flight counts, select the one where the predicted difference has largest magnitude, breaking ties by lowest station number.

| Held receiver | Predicted A / B | Archived A / B |
|---|---:|---:|
| 1442 on Level 3 | 3 / 5 | 3 / 5 |
| 1848 on bounded Level 202 | 8 / 4 | 8 / 4 |

The held outcomes were checked on the existing archive after the predictions were made. These are conditional predictions from supplied preparation schedules. Seven-shell checks and one full comparison bank leave an eight-shell correlation free to change measured hits. The data do not select a natural distribution over openings or measure a matter-wave phase.

Run `python3 -IBS read.py --predict` here for the contact-chart forecasts without opening the shell-flight archives. Run `python3 -IBS read.py` for the comparison against both ends of each paid contact in all 6,561 settings per panel. The reader checks all eight choices of omitted shell and the entire distance-eight front, including the held receivers. [Level 3 tickets](../shells-3.json.gz) · [Level 202 tickets](../shells-202.json.gz)
