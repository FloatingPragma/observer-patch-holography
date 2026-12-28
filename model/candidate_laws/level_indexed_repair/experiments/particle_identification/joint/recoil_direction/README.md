# Can a captured work deposit be identified as a freely recoiling mass?

The same +1 and neutral sources that completed the [two returning circuits](../recurring_charge/README.md) each deposited one recoverable unit at G = 32676889. A new incident payment then displaced that whole work difference. In eight of the sixteen unmarked science comparisons it **went straight back along the incoming contact**. An initially resting free target of any positive mass must recoil into the forward hemisphere in an isolated elastic two-body encounter. Thus taking this backward work track as the target momentum fails that mass test. The measurements do not determine a numerical rest mass. [Plan](PLAN.md) · [Paid records](books.json.gz)

## The probe and its controls

On all source runs the 17 scientific payments through capture match the prior flight in their individual doors and order. The signed assay on a disposable copy still reads +1 or 0 at capture. The sign is that of the entire preparation. G's stock has zero weight in this assay. The recovered work remains at G without another admission. A matched empty-target copy starts without the source grant. A direct-deposit control prepares the same work at G without the flight.

Prepare two previously unused neighbours of G, L = 32676876 and R = 32676866, each with one resident. A fresh grant at either J = L or R makes J pay G on its own credit zero. Allow ordinary service without further funding. G's next door is preset toward either K = L or R. With the earlier captured target, G pays K on its own credit two and K receives on credit one. In the empty-target copy the same incident ticket fills G and no second payment occurs. The two stations price their next tasks on separate copies of each cut. Every successful task has a ticket at the payee.

| Cut | Cost at G, captured / empty | Cost at K, captured / empty | Location of the whole extra holding |
|---|---:|---:|---|
| Before the fresh probe | 1 / 2 | 1 / 1 | G |
| Immediately after J pays G | 0 / 1 | 1 / 1 | G |
| Immediately after G pays K, or clearance of the empty arm | 1 / 1 | 0 / 1 | K |

Both probe origins were crossed with both outgoing sides at both receipt priorities for both scientific sources. Fixing G's door fixes K even when the probe changes side. For example, on a return to L, the additional holding lets L immediately pay 32670739. The empty-target copy needs a grant for this same task. On marked copies, J pays G with probe bit 2, and K receives both the original source bit 1 and the probe bit 2. Every paid direction and the three task-price comparisons survive the marker change. A marked direct deposit at G also gives both bits in the return. These measurements follow the effect of the stationary preparation without assigning the returning ticket exclusively to its original resident or its incident trigger.

## A sign test independent of the mass scale

In units \(c=1\), write the incident four-momentum as \((E,\mathbf p)\), the initial target as \((M,0)\), and the target gain as \((T,\mathbf k)\). If just these two bodies exchange four-momentum and each keeps its own rest mass, then

\[
 (M+T)^2-|\mathbf k|^2=M^2,\qquad
 (E-T)^2-|\mathbf p-\mathbf k|^2=E^2-|\mathbf p|^2 .
\]

Subtracting gives \(\mathbf p\cdot\mathbf k=(E+M)T>0\) for nonzero recoil and positive energies on the physical branch. The projectile's rest mass cancels; it can be zero. This is a necessary condition for identifying a free recoil before choosing an energy unit or fitting a target mass. [Checked finite implication](RecoilDirection.lean)

On the eight same-contact returns the ordered work bearings are J → G and G → J. Interpreting reciprocal travel on this link as opposite momentum directions gives a negative dot product for nonzero incident and recoil momenta. The sign survives directional uncertainty if the two half-angle errors sum to less than 90°. Physical collimation to that accuracy and isolation from the guide have not been measured. The records also admit scattering of the probe by the detector, retention of the original resident, or momentum carried by other degrees of freedom. Pricing a task establishes what work went where. A free mass measurement needs an independently identified recoil carrying momentum and a bound on the guide's exchange. [Complementary two-bearing mass prediction](../BEARINGS.md)

The [same-station comparison](same_meter/README.md) tests the other track assignment. J prices three tasks immediately before sending and after receiving its return. The sorted prices tie exactly on all eight unmarked reversals.

Run `python3 -IBS read.py` for the independent archive replay and `python3 -IB acquire.py` with the native dependencies for both physical collars, widths five and nine. The 64 preparations include both source signs, direct deposits, blanks and the marking controls. From the repository's Lean directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/recoil_direction/RecoilDirection.lean`. [Reader](read.py) · [Acquisition](acquire.py)
