# Can two Level 202 observers distinguish a change of simultaneity?

Two Level 202 histories agree on 1,811 shared events and 5,433 immediate dependencies. Their records distinguish which event supplied another. They do not measure a Lorentz transformation. In a 19-event interval, a Lorentz time map and a common-slice time map agree on all spatial readings and all five local clock values assigned to the moving origin. Both preserve every native dependency and incomparability. They disagree on the timing of the same named remote event pair. [Replay and exact chart comparisons](moving-frame-compare.json)

## Shared events and clock records

The two observers have offsets `1597151118` and `1597151106`. The replay matches the released central first receipts and authenticates the two histories through local version 16. The interval for the chart test runs from the central preparation to version four. It contains 81 ordered pairs and 90 incomparable pairs. Among its owners only `1597151106` and `1597151115` have booked material hands, with respective exposure pairs 97/181 and 98/182. Each exposure belongs to a terminal appointment. None of the 19 interval events has a matched phase sample. There is no independent observation of motion of a frame origin on this interval. [Causal order and event keys](../observer_tests/causality/ORDER.md) · [Material hand readout](../CLOCKS.md)

## A held comparison that distinguishes two time assignments

Take the explicit 2+1 order embedding in [the finite causal fit](../observer_tests/causality/order-geometry.json). In this mathematical test the fixed landmarks retain their chart coordinates. Grant the central origin an independently specified uniform motion along $x$, crossing $x=0$ at its version-two event, which defines $t=0$. In granted chart units with cone speed one, test the rational velocity grid $v=2n/(1+n^2)$ for integers $n$ starting at three. At $n=16$ both signs of $v=32/257$ allow the following exact comparison on all 171 pairs. The grid chooses a counterexample and does not estimate a native velocity.

| Assignment | Moving spatial coordinate | Moving time coordinate |
| --- | --- | --- |
| Lorentz | $x'=\gamma(x-vt)$ | $t'=\gamma(t-vx)$ |
| Common-slice rival | $x'=\gamma(x-vt)$ | $t'=t/\gamma$ |

Here $\gamma=257/255$. Both time assignments read $t/\gamma$ on the moving origin $x=vt$. The two assignments also give the same $x'$ and $y'=y$ at every event, including events excluded from the clock calibration. Testing both assigns the same strict before/after or incomparable relation to every pair in the released interval. Exact rational arithmetic checks each comparison independently of the code that builds the original order embedding.

The held station events `(1597151113, 3)` and `(1597151106, 3)` are assigned equal times in the fixed chart, with separation 113 along $x$. A Lorentz clock convention gives a moving-frame time difference of $-3616/255\approx-14.1804$ for $+v$ and $+3616/255$ for $-v$. Common slicing gives zero in both directions. These are different predictions for an off-origin clock survey. Without an operational synchronization rule, the difference alone can describe a change of time coordinates. The finite common-slice assignment makes no claim to replace the physical Lorentz law.

## A clock comparison without distant synchronization

For a physical discriminator, compare two identically calibrated clocks when they part and when they reunite. One stays with the fixed landmarks. The other follows two equal uniform legs with opposite velocity. The Lorentz and universal-rate laws then predict different elapsed readings at the shared reunion event. On the granted motion above, a stay-clock reading of 400 chart units gives a traveller reading of $102000/257$, about 396.887, on the Lorentz law and 400 on the universal-rate law. Actual acceleration intervals must be kept short compared with the expected difference or included using independent trajectory readings. The same clocks should also agree on a no-motion run.

Separate supplied timing controls exercise the registered two-mode clock detector against both the off-origin and reunion comparisons. The controlled counts distinguish the rival inputs with a simultaneous 99 percent absolute counting allowance of 0.002011 per probability. This establishes detector sensitivity under the chosen phase calibration. A native result needs a moving, duration-sensitive clock tracked by independent geometry and matched to the same departure and reunion events as a calibrated rest clock. Shifted chart coordinates and terminal exposure words supply neither record. [Supplied radar and clock benchmark](RADAR_STATIONARITY.md) · [Formal comparison of calibrated observer charts](../../../../Lean/Geometry/LorentzOverlapCocycle.lean)

From the RER root, run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.spacetime.moving_frame_compare "$MATERIAL" --verify
```
