# Controls and falsifiers (G3)

**Local grade Partial. Filing verdict HOLD.** Every control below was executed in the research record before this package was written. They are retrospective, and a future task would freeze them again with this prior knowledge disclosed.

## Claims, falsifying records and executed controls

| Claim | Record that would falsify it | Executed control and outcome |
| --- | --- | --- |
| A born or booked charge can leave a stationary circulation, which single-seam and single-path readings carry | Zero circulation after a closed route; equal single-path readings at every update | On the radius-24 camera 34 of 37 ordinary births and 123 of 126 bookings retain a stationary circulation; the births at ranks 13, 16 and 28 do not. A charge carried around a ten-seam circuit leaves +30 or −30 electric thirds around it at every free update, with all terminal charges equal. On the six specimens the two-edge direct-path reading changes with the counted updates on 6 of 6 specimens. [camera-electrostatics.json](data/camera-electrostatics.json) · [route-memory.json](data/route-memory.json) · [terminal-voltage.json](data/terminal-voltage.json) |
| The two-terminal meter reads voltage and cancels circulation | A nonzero voltage after a closed route; an open hop and its reverse that do not read opposite values | Closed forward and reverse routes read 0. The open hop and its reverse read +2.635611 and −2.635611 electric thirds. A neutral launch leaves no circulation. Commissioning the ten-seam circuit itself as a face changes its +30 to −10/3 after one update. [route-memory.json](data/route-memory.json) |
| The held voltage equals its charge-placement forecast | Any counted update at which the voltage differs from the forecast | Equal at 0, 1, 3 and 8 updates on all six specimens. This gate is an identity once DE = ρ holds (item c below). |
| The immediate inverse restores the prebooking reading | A different voltage contrast after the inverse | Restored on all six specimens, before and after values 1.546410 to 2.337331 electric thirds. |
| An independent apparatus recovers the voltage | Path-bank means outside 0.2 thirds of the forecast, or bin frequencies outside 0.04 of the computed path law | Largest bin discrepancy 0.01647 over the 18 bins. The path counts are seeded draws (seed 200612, 4,096 paths per specimen) from a path law computed exactly from the graph (item d). |
| The potential follows A + B/r on enrolled-hop shells | A three-shell contrast within the bound that admits A + B/r | The recorded contrast is −0.03156373236 whole-charge units, so every A + B/r misses at least one of the hop-9, 13 and 17 means by more than 0.01578186. All nine held means exceed the two-shell forecast (hop 9: +0.002467, hop 12: +0.044416, hop 17: +0.134340). The claim of an inverse-hop profile on this component is rejected by the record. |

## (a) Changed-law control on the row's own object

Not run on the row 20 object. The seam gain is the piece of the law that a changed-law control would change: at gains ½, 0 and 2 each owner's Gauss comparison fails, which [`cuts_agree_iff`](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/SeamGain.lean) proves on every finite owner graph and the [gain sweep](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/README.md) shows on one cell and the Level 1 sphere for row 01. On the six specimens a gain other than one is predicted to break DE = ρ and with it the voltage identity; that prediction is not run. A changed law that keeps Gauss and changes the profile of the potential (another seam weight, another face rule) is not run either; the shell profile is a property of the enrolled graph under the declared unit seam weight.

## (b) Planted effect the instrument detects

A layered graph with an exact A + B/r profile, built so that the unit flux crosses r(r + 1) equivalent seams between hops r and r + 1, passes the inverse-hop forecast under both source signs, and the three-shell meter reads exactly zero on it and resolves signed single-shell perturbations ([test_camera_shells.py](../../model/candidate_laws/reciprocal_seam/openwave/row_20/test_camera_shells.py)). On a complete small circuit the path sampler recovers each contact weight and the full detector law ([test_terminal_voltage.py](../../model/candidate_laws/reciprocal_seam/openwave/row_20/test_terminal_voltage.py)). The planted controls test the instruments and earn nothing for the row. `headline.py` repeats the planted check on an exact A + B/r profile (contrast 0).

## (c) Gates that are identities

- Voltage equals forecast at every update: V_uv = ψᵀDE = φ(u) − φ(v) holds whenever DE = ρ, and the face step keeps DE because DC = 0. The gate tests the implementation of the declared seam rule and face step. It cannot fail on a correct implementation.
- Path-law mean equals forecast: the expected oriented loop-erased path is the calibrated unit current (Wilson's construction), so 3p₃ + 6p₆ equals the forecast by the matrix-tree identity.
- Inverse restores the prebooking reading: the registered booked swap is reversible by construction.
- The three-shell weights null every A + B/r by construction; the contrast is a measurement, its zero set is an identity.

## (d) Intervals, selections and power

The only statistical statement is the path bank: 4,096 loop-erased random paths per specimen at seed 200612, with simultaneous 99% coverage for the six means within 0.2 thirds and the 18 bin frequencies within 0.04 under Hoeffding bounds and a union bound. The draws come from a law the receipt also holds exactly, so these gates test the sampler and the exact identity carries the claim (caution 7.40). The six specimens are the lower-Z and upper-Z catalogue representatives at three settlements; they were not selected by voltage. Every other number in the package is exact rational arithmetic, rounded only for display. No power calculation is needed for exact statements.

## Beyond the window

Beyond the reference shell at hop 18 the mean potentials of the 894-station component stay between 1.619314 and 1.651489 whole-charge units out to hop 33. With the reference stations moved to hop 10 the hop-9 excess is +0.009066; on the radius-16 aperture with the same stations it is +0.009781. [camera-shells.json](data/camera-shells.json)
