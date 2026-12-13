# Can a lower move while a trapped line stays unchanged?

**Yes on one Level 202 aperture.** Observer 1596276371 loses the lower
and 1596276374 gains it. An oscillation prepared before the transfer
continues exactly as if nothing moved. Delay the same exchanges and
the final charge reports agree while the oscillation changes. The
trapped work is therefore insufficient to price that lower.

[Readings](readings.json) · [Exact comparison](measure.py) ·
[Collider replay](check.mjs) · [Independent tests](test_trapped.py) ·
[Scalar proof](Trapped.lean)

## What comes from the archive

Use the [OW-04 openings](../../../../../row_04/confined_birth/README.md)
in release `20261203-electric-seams-v1`, run `level202-r7904`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Of 1,189 previously selected pairs of faces, 26 have a strict opening
on a common contact. Fourteen recorded a transfer and twelve recorded
zero. The mounted check verifies all 292 rim contacts and the seven
sharp signs used below. The repeated measurements and transfers are
calculated follow-ups.

On [faces 25430278 and 25430279](https://ldc.floatingpragma.ai/catalogue.html#pairs/all/25430278-25430279/0)
add 1596276000 to every short address. Observer 371 started with a double,
369 with a vacancy. Their strict opening recorded zero current. The
settled sharp reports at (448, 368, 370, 371, 369, 380, 374) are
(+1, +1, −3, −3, 0, +1, 0) in thirds, all singles. Use this sharp
preparation on fresh copies. The distinction between the three colours
is immaterial. Every relay regains its original label even when all
seven stocks are tagged separately.

## Compare a single contact

Supply serial full exchanges on enrolled links after primary service,
outside the [production sibling booking](../../../../../../SPEC.md#material-repair-and-booked-measurements).
No claim is made that the booking wave releases its protected partners
for these transfers. Keep the field parked during a batch and use one
declared area-weighted step per matched continuing record between batches.
Start with the archived electric changes and zero magnetic change.
Exchange 371–369, wait once, then exchange back to launch an oscillation.

Number the contacts 0 through 5 in this order. They are 448–368,
368–371, 370–371, 371–369, 369–380 and 380–374. Apply
`3 1 0 2 4`, wait once, apply `2 4 3 5`, wait once and apply
`0 3 1 4 3 5`. For the late control use both waits before any of the
15 exchanges. For idle keep both waits with no transfer. For the quiet
control omit only the two launch exchanges. Keep the launch wait.

Observers 371 and 369 read opposite electric changes. With 371's sign,
the predicted first three readings after the program are

| Program | Lower ends at | First | Second | Third | Line work |
|---|---|---:|---:|---:|---:|
| Idle | 371 | −20/81 | 451/1458 | 8201/13122 | 1/24 |
| Transfer | 374 | 203/162 | 1319/729 | 13942/6561 | 1/24 |
| Late | 374 | 223/81 | 1562/729 | 13547/13122 | 971/5832 |
| Quiet | 374 | 3/2 | 3/2 | 3/2 | 0 |

The transfer adds a steady 3/2 to the idle readings. A single reading
would mix that offset with the oscillation. For readings a, b, c, use
the [one-contact reconstruction](../../../../../row_04/confined_birth/single/README.md).
The steady part is G = (9a − 11b + 9c)/7. The line coordinates are
x = 14(a − G) and y = 6(b − a) + x/3. The first two readings with a
known G predict the third. The conserved line work
(x²/7 + y² − xy/3)/216 uses the [quadratic convention](../../../../../row_26/catalogue_source/README.md)
with κ = 18 for sharp changes. It omits other lines, steady fields,
common backgrounds and apparatus work.

## Why two waits suffice, and where a transfer is impossible

For face incidence C and area matrix A, use the two corner counts
interchanged with opposite signs, divided by their gcd, as the entries
of u. Set d = Cu. The replay checks Cᵀd = 7Au including the exterior
neighbours. For x = dᵀE and y = uᵀA b with magnetic readings b the
free step is

    y′ = y − x/3,    x′ = x + 7y′/3.

On the worked contact dⱼ = 3 and the area-weighted norm of u is 6.
The contact sees x/14 and a steady offset between bookings, by the
[confined-line identity](../../../../../row_04/local_current/README.md#recovering-the-oscillator).
The launch gives (−7, −3). In transfer order the three batches add
27, −33, 27 to x. The free step R satisfies 9R² − 11R + 9I = 0,
so these kicks cancel **both** coordinates relative to idle for every
common input. Other field components can still distinguish the runs.
The Collider check propagates every seam of the finite patch. The
projected identity needs no assumption about the missing exterior field.

For a stronger restriction take differences from idle starting at zero.
Allow any integer writes that change endpoint charges by opposite amounts
on the recorded seams and any integer waits. Denominators are powers
of three, so these differences can be reduced modulo seven. Free steps
preserve x modulo seven. On each connected patch the code constructs
a potential φ with φ(b) − φ(a) = dₐᵦ modulo seven on every oriented edge.
A write j increases the charge at a by j and decreases the charge at b
by j. Hence x plus the change in the sum of φ times charge is zero
modulo seven after every operation.

Moving a lower to a neutral site and restoring every other charge
requires equal potentials at the two sites if the line is to remain
unchanged. The [register](readings.json) checks both ends of every
opening. On all **24 pairs of six-corner faces**, each end is alone
in its class. On the two 12-and-6 pairs the double end has one other
candidate destination and the vacancy end has two. Only the worked
transfer above is asserted achievable here.

On that patch the edge equations even hold modulo **14** with 371 and
374 differing by 7. Thus all batches together must write 7 modulo 14
to x before accounting for free steps. With zero waits that cannot
vanish. With one wait, restoring y first forces the write before the
wait to vanish, then restoring x forces the final write to vanish.
Two waits are minimal for this transfer in the stated class. No
minimality of the number of exchanges is claimed.

This is an exact obstruction on the registered links for unchanged
quadratures. It gives no sensitivity floor over arbitrarily long waits.
Other currents through external contacts, extra charge changes and
independent drives of the field lie outside it. All four programs keep
the material count fixed. The comparison supplies neither an absolute
work above vacancy nor a particle assignment for the distinct
[OW-02 lead](../../../../catalogue_balance/README.md).

From the RER root, omit `--mounted` for the saved-input replay.
The mounted check uses My Passport and the adjacent Collider checkout.

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.trapped
d=model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer/trapped
python3 -B -W error -m "$m.measure" --mounted
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_trapped"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Trapped.lean")
```
