# Does the BC return work set a free contact gap?

**2a · The same two-booking work and both outside electric histories
through the return admit different free BC gaps.** A third absolute
reading at Q distinguishes the launches. The pulse and free contact
are separate simulated follow-ups on fresh copies.

[Exact readings](pulse_gap.json) · [Launch and replay](pulse_gap.py) ·
[Independent checks](test_pulse_gap.py) · [Return work](../row_26/return_work.md)

## Fixed stock, different initial fields

Use the [settled eleven homes](../row_26/settled_bc.json) at Level 202
r3000, release `20261203-electric-seams-v1`, seed 2026120202, shot zero,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
B (1597177784) has a lower single and C (1597177736) an occupied
neutral. BC is oriented B→C. A full exchange adds δ = 3 in electric
thirds. The archived primary **change** leaves the absolute start E open.

Supply a balanced example. The eleven charges sum to −1. Put +1 outside
at G's neighbour X (1597177765), with Y (1597177786) vacant. The
[separate P experiment](../row_26/tap_stock.md) starts from the archived
0,−3 there. Only the field response per unit jump transfers between
these preparations. Route the tree flux by setting each edge
outward from G to minus its downstream charge, set all other entries
to zero and start with zero magnetic readings. This gives E = 0.
Add one or three copies of the nine signed face boundaries in
`CYCLES` on the [registered chart](../row_26/rail_flux.md). They have
zero divergence, preserving every charge. These are hypothetical
launch fields, with no requirement that their total initial energies agree.

## Field copies

Hold the stock between bookings. At their own first and second field
writes B and C book the whole exchange and its inverse respectively.
Use matching copies with no bookings. P and Q count their corresponding
[local field writes](../row_27/rail_match.md). For each unit circulation
the signed BC readings shift by −1 at launch and after both writes.
The P and Q shifts vanish at all three stops, on either arm. The exact
check propagates the fields forward and independently pulls the three
tap rows back to initial face coefficients.

For all three launches the booked records from launch through return
are P = (0, 1/3, 119/162) and Q = (0, −1/18, −5/18). With χ = 1/108,
the two increments of the [field invariant](../row_26/rail_work.md)
sum to W = −χδ(E_final − E) = 101/5832. The corrected price is
W + χδ(E_off − E) = **1/72**, with E_off the BC reading at write two
without bookings. Q₂ booked minus off is −1/6. All booked-minus-off
traces agree across launches by linearity. A third **absolute** Q
reading shifts by 31/486 per unit circulation. An absolute BC reading
already separates them at launch, and the two individual work increments
need not match.

## Free contact copies

From the same respective **starts**, park the faces and other contacts.
Allow one unbooked BC material write. Ask C for the lower single, rate p,
or on independent copies read the odd outcome o of the full exchange S,
including the field, without a prior charge measurement. Count all trials.
The two-order contact generator is g(I−S) + χ diag(E²,(E+3)²), g = π/4.
Removing its common phase gives diagonal entries −d,d and off-diagonal
−g, where d = (6E+9)/216. Thus

    w = hypot(g,d),   p = (g sin(w)/w)²,    o = 1/2 − p d/g.
    d = g(1/2 − o)/p,   contact gap = 2w.

| E | p | o | Gap per material write |
|---:|---:|---:|---:|
| 0 | .49969808 | .47349019 | 1.57300526 |
| −1 | .49996645 | .49115865 | 1.57104192 |
| −3 | .49969808 | .52650981 | 1.57300526 |

The mirror pair agrees in hop rate and reverses the odd bias. At the
declared g, absolute errors ε on both rates give gap error at most
2(g+1/24)ε/(.49−ε) for ε < .49 here. At ε = .0001 this is below
.00034, enough to separate the first two gaps. This is a resolution
requirement. The inference uses the calibrated isolated generator and
a coherent sign analyser.

## Which extra comparison would fix the unit?

On the base launch, an independent work meter on the controller could
test a specific number. Use the [four material rates](blind_gap.md)
to obtain χₘ. Define positive work as energy delivered by the controller.
Subtract the common overhead measured on a matched blank. Include
both switches and independently account for losses specific to the
bookings and any energy retained outside the field. The proposal that
the field and material use
one unit predicts

    W_meter / χₘ + 3(E_off − E) = 3/2.

Here E_off − E = −10/81, so the meter should report **101/5832**
in the material convention. Calling the corrected 1/72 the controller
reading would fail this comparison.

To see why the existing comparisons leave this test open, multiply
the whole [prescribed-current field action](../row_26/rail_work.md)
by a positive constant, leaving the isolated material operation
unchanged. All free field equations, specified jumps and field
observations are unchanged. So are later choices depending only on
these observations, by induction on the sequence of choices. The
assigned work scales by that constant. This gives indistinguishable conversions
on the tested operations of unchanged v4. A [bank](../row_13/spread_bank.md)
whose payouts were set by that very assignment would reproduce it by
construction. A measured transfer requires an independently calibrated
exchange of work with the controller.

The change in the free gap tests which absolute field was prepared.
Matching a field price to a material energy would further require a
measured transfer on a common clock, including switching work. Neither
a rest mass nor a breakup threshold follows from these separate copies.
