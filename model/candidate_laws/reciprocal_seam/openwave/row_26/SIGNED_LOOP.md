# Can reversing the source change how long the probe takes?

**Not on the tested Level 202 electrical reader.** A native stock made one booked circuit around the middle of three enrolled faces and returned all stocks to their original readings. Reversing that tour changed the middle curl from +18 to −18 charge thirds in the monitored orientation. A separate test write, first from one outer face and then from the other, produced the same corrected far-face trace in both directions and for both source signs. This separates a signed source write from a signed delay. [Exact records and manifest digests](signed-loop.json)

## What the observers compare

Use the rank-49 radius-7,904 chart in release `20261203-electric-seams-v1`. The shared middle face contains observing stations 1557806148, 1557806856, 1557806904, 1557806884, 1557806168 and 1557806192. Use the previously calibrated outer face of the [two-seam cadence experiment](../row_29/layer2_receiver/README.md) at each end. The same charged stock performs the bookings. The preparer chooses the opposite tour around the middle face while matching final stocks and leaving the detector and field updates fixed. The source write is a tagged, finite electrical impulse, not a calibrated mechanical mass current.

Each transmitting face checks +3 outward charge thirds on each of its six signed rim links for the separate probe. The receiving face compares its six oriented seam readings and recovers its first magnetic response relative to a no-probe arm at the **same source sign**. Both directions first respond at field update 2. The first response is \(1/9\) charge thirds and the full eight-update traces agree exactly. A recurrence using only the registered signed face incidence predicts the reverse trace independently. No operation measured elapsed proper time.

| Make this comparison on the same apparatus | Source-and-route-odd delay in update units |
| --- | ---: |
| Original reciprocal electrical comparison | 0 |
| Insert a fixed extra wait at one head in both source arms | 0 |
| Insert a known wait that switches direction when the source switches | +2 |

If \(T_{s,AB}\) is the first response at B when A releases the probe and the source sign is \(s\), the measured contrast is
\[
(T_{+,AB}-T_{+,BA})-(T_{-,AB}-T_{-,BA}).
\]
Station or route delays independent of source sign cancel. The added waits qualify that subtraction in booked updates. They are controls, not simulated frame dragging.

## What this does for the OPH chain

The finite weak-field tower predicts an off-diagonal metric response to an appropriately normalized, conserved **mechanical momentum current**. A timing comparison odd under reversal of that current and of the probe route can test it. The circulation used here is native electrical storage with a booked sign. On this fixed three-face chart its free equations are linear and independent of that source write. Opposite source signs cannot create a propagation delay in the calibrated electric reader. The result is scoped to these operations, not a bound on all OPH gravitational responses. [Weak-field and GEM audit](NEWTON_GEM_AUDIT.md)

The smallest next test keeps this reciprocity control. Independently measure the stress-current component, compare the same signal on a proper clock, and retain the matched static limb of the experiment. For that limb the same observers have to hold proper volume fixed while comparing the entropy and physical rim area on one causal region. The existence of a reciprocal electric wave does not discharge those physical premises or set \(G_N\). [Same-region stationarity and work](CONSISTENCY_SETUP.md) · [Physical theorem premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L173)

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.signed_loop --verify
~~~
