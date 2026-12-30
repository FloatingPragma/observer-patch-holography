# One common arrival with two different launch times

**Six receivers together can obtain exactly the same books from two launches twelve pilot marks apart.** On a bounded Level 202 ring, the shared arrival follows 14 pilot receipts at observer 32670726. It occurs on one of 320 early trials and 88 of 320 late trials. At the source, the ticket is the third issue in the early case and the first issue in all 88 late cases.

[Forecast](PLAN.md) · [Level 202 books](level202.json.gz) · [Complete Level 1 books](level1.json.gz) · [Acquisition](acquire.py) · [Independent reader](read.py)

## 2a and 2b · What the receivers see

Repeat the [single-grant experiment](../../README.md) on each of its 320 recurrent openings. Each of the six outlets now has a separate exterior motor. Each motor pays its three doors once per round, with one payment to its receiver. The motors never pay the ring. Each ring station begins with one resident. Supply one grant at 32670721 after the chosen pilot round, on separate copies of each opening. Buy a motor round before each science issue. Keep the exterior deposits and continue until every receiver has counted 28 pilot receipts. A blank gives all marks and no science arrival.

| Pilot rounds before admission | Science arrivals across six receivers | At 32670726 after exactly 14 pilots | Other cells shared with early |
|---|---:|---:|---:|
| 1 (early) | 320 | 1 | — |
| 13 (late) | 320 | 88 | 0 |
| 14 (control) | 320 | 0 | 0 |

A cell is a receiver and its own preceding pilot count. At 32670726 the pilot payer is 32670723. The science payment after 14 pilots is receipt 15. The six receivers' complete compact books agree across all 89 hits of that cell. Each of the five other sources reproduces the early and late totals with its own outlet as the sole overlap. The reader checks all 4,160 single-grant trials per mounting against the original science paths. Complete Level 1 and Level 202 on collar widths four and six give identical counts. Relative service rates and appointments are supplied. No conversion to propagation time in seconds is used.

## Could one complex amplitude per cell give these readings?

Test a **common passive linear map** from orthogonal early and late inputs. Suppose the squared modulus of each output amplitude is the cell count divided by 320. This uses the complete equally weighted menu as the probability law. Each output column then has unit norm. Contractivity forces the columns to be orthogonal, since any nonzero inner product would give a normalized superposition with output norm exceeding one.

Only the common cell contributes to that inner product. Its magnitude must be $\sqrt{88}/320$ whatever the phases. This excludes the scalar model without assuming reciprocal propagation, time translation symmetry or nearest-neighbour couplings. If every measured probability instead receives a common efficiency factor $\eta$, the largest eigenvalue of the two-column Gram matrix is $\eta(1+\sqrt{88}/320)$. Contractivity requires **$\eta\leq 0.971520$**. The extra-round control admits orthogonal scalar columns even at full efficiency.

At full efficiency the two vectors in the shared cell must themselves be orthogonal if the model allows unresolved components. A balanced coherent input with variable relative phase would therefore give constant probability $89/640$ there when all components are counted. The excluded scalar fit would give fringe visibility $2\sqrt{88}/89$, about 21.08%. The launch trials measured populations separately. Coherence, the relation of paid work to quantum probability, and the physical origin of any extra component are open.

**The guide already supplies a distinction.** In the rare early trial the grant travels a full circuit in each direction before exiting. Every late hit here goes straight out. The same opening never gives a shared cell for its own two launches. Retain the opening index as an additional output label and assign amplitude $1/\sqrt{320}$ to each observed label and cell pair. The two columns then have disjoint support and unit norm. This constructs a fit for this pair without intrinsic polarization. An independent analyzer on the same travelling signal would have to distinguish polarization from such retained records.

## A bound on a common linear clock model

Let $K_t$ be the six-by-six arrival count matrix at delay $t$ after admission, divided by 320. A further hypothesis is one time-independent recurrence $K_t=CA^{t-1}B$ for all six inputs. The early records give $K_{13}=I/320$ and zero matrices from 14 through 25. Thus the block matrix $(K_{i+j+1})_{0\le i,j<13}$ has rank 78 by reversing the block columns. Its factorization through the stacked $CA^i$ and concatenated $A^jB$ requires at least 78 state coordinates. A shift register holding 13 consecutive six-component outputs realizes the count kernel with exactly 78. This measures the memory cost of this linear description including its delays. Neither 78 particle states nor an invariant speed follows.

Run `python3 -IBS read.py` for the archive-only checks. Run `python3 -IB acquire.py` with the native dependencies for all three mountings.

Five further reflections distinguish all enrolled early and late common arrivals. Exporting the traveller and restoring one unit reproduces the comparison. [Measurement and controls](returned_arrival/README.md)

[Three actual readings on one returned grant](joint_readout/README.md) distinguish all eight prepared marks. A change of guide separately selects the return outlet.
