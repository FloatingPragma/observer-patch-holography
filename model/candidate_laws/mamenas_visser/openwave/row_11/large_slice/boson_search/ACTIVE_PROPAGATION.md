# Native propagation at the active optical link

A change to one native repair reaches the ordinary terminal detector of the adjoining owner. The four exterior shared comparisons and the terminal detectors beyond that pair have identical records in the coupled replay. The geometry and protected sector readings explain the cutoff for every number of bookings. At two exterior observers the measured response also fails a free nearest-neighbor wave equation. These conclusions apply to the same clear gateway on which the prepared polarization analyzer distinguishes circular and linear launches. [Propagation receipt](active-propagation-lags.json) · [Polarization comparison](PHOTON_TRANSVERSE_SIGNS.md#two-transverse-linear-polarizations-on-an-active-link)

## Which comparisons change on a native clock?

The source is row 9,322,124, port 10. Its active gateway joins row 9,322,116, port 8. At 31 dates, sweeps 501, 517, …, 981, leave the donor’s local turn parked on internal seam (10,11), its last internal booking at port 10 that sweep. Keep that comparison’s sign bank, the other endpoint’s turn, the eight sign draws on each subsequent comparison, the ordinary endpoint rotations and both terminal readers. Each intervention starts afresh from its own original pre-booking history. This controls one native repair in the original preparation. The comparison supplies no new source stock or polarization launch.

| First change in the adjacent receiver’s conditional terminal probability | Number of the 31 impulses |
| --- | ---: |
| On the impulse sweep | 12 |
| One sweep later | 9 |
| Two sweeps later | 3 |
| Four sweeps later | 2 |
| Unresolved through eight subsequent sweeps | 5 |

A change here means an absolute terminal probability difference above $10^{-9}$ on at least one of the twelve receiver ports. These are paired predictions of the instrument with and without one native turn. The binary readings, with the same random draws, also differ immediately for one impulse and differ at lag eight for 20 impulses. The 26 resolved first changes occur 3.290–22.829 reference visits after the receiver’s last terminal reading before the intervention (outward-rounded bounds). This is the receiver’s own unperturbed clock. Port 1 is its lowest internal-only clock port. Each of its five internal comparisons contributes its calibrated trace angle divided by its four-minus-sign reference angle. A sweep can contain several reference visits. The interval includes the part of the sweep before the gateway booking. [Clock calibration](../../../../../../experiments/mamenas_visser_formation/center_clock.py) · [All individual responses](active-propagation-lags.json)

## What the exterior observers record

The four exits join rows 9,322,116–9,322,118, 9,322,116–9,322,137, 9,322,121–9,322,124 and 9,322,124–9,322,126. The verified protected sector tags in this order are (0,1), (1,0), (0,1) and (1,1). Each exit is antipodal. On that contact the common turn is the identity at every count. The first three contacts have a fair comparison sign for every incoming orientation because their sectors are orthogonal. At the fourth contact both endpoints are marked. A within-clear-sector change leaves every marked stock unchanged. A mixed-sector bank stays fair, and every marked–marked bank uses the same two marked readings. Induction using common draws on the ordinary schedule keeps every exterior sign, stock-dependent terminal reading and clock unchanged. Recording a sign on an identity turn can convey information in general. The sector test on these four particular exits is essential.

At the 31 interventions and nine lags, the paired replays compare 8,928 distinct exterior sign bits and return zero changes. Terminal click probabilities and bits agree on all four exterior owners and their four active partners. The signs in these *counterfactual* comparisons include fresh histories produced by the parked turn. For the unperturbed arm we separately retrieved 11,952 bytes in version-matched S3 ranges spanning rows 9,322,115–9,322,138. At sweeps 1, 500–509 and 1,000, ten selected owners reproduce all 29,664 tested distinct original signs and 2,880 original terminal bits. Duplicate endpoint copies of shared signs are checked but counted once. [Pinned S3 ranges, offsets, original bytes and wiring](active-propagation-source.json) · [Executable replay](active_propagation_lags.py)

## What the timing data say about dispersion

Use the ordinary terminal click-probability change on each owner’s unique active gateway port as a trial scalar wave observable $u$. In the paired intervention at sweep 501 the receiver’s $u$ is −0.086986083 at sweep 504. At the receiver’s two exterior neighbors $u$ vanishes for every sweep. Each exterior neighbor has exactly one neighbor with nonzero $u$ at that date. Its three-neighbor normalized spatial Laplacian therefore has absolute value $0.028995361$. Every centered temporal difference of its own signal is zero on its native clock. A mass term proportional to $u$ also vanishes there.

Thus a source-free nearest-neighbor equation $\partial_t^2u=c^2\Delta u-m^2u$ fails at these witnesses for every nonzero $c$, with any $m$. This is a finite test of a specific proposed propagating field, on the registered native repair and terminal instrument. The remaining adjacent clock response measures a delay over one link. It supplies neither independent physical wavevectors nor a dispersed pulse at a second material distance. A demonstration of gapless dispersion requires a source and field map whose data distinguish frequencies at independently measured momenta. [Finite light-signal theorem and hypotheses](../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

Replay offline from RER. The input contains the fetched byte ranges and their SHA-256 digests.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.active_propagation_lags
~~~
