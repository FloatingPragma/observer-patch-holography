# Can a boundary team recover the work of the two contacts?

**2a · Yes.** On both [paired preparations](paired_work.md), the
electric and magnetic energy inside faces 3, 7 and 8 decreases. Add
the measured outward flow and the team recovers **−1/36 and +1/36**.
Expanding the region to include the merged face 6 gives the same two
answers. The pulse energy is +1/18 in both.

[Exact sums](face_balance.json) · [Replay](face_balance.py) ·
[Local checks](test_face_balance.py) · [Field action](rail_work.md)

Use the same simulated Level 202 follow-ups, release
`20261203-electric-seams-v1`, with both [manifest digests](paired_work.json).
The B,K and D,L teams make opposite bookings after the first and
second field writes. Observers on each [registered face](../row_27/eleven_faces.json)
compare oriented electric reports at launch and return, and on boundary
links immediately before and after each **free** write. Include the
adjacent magnetic reports at the intervening magnetic write. Bookings
change the electric readings separately. These are supplied appointments
on local records. The calculation carries the two extra layers of faces
needed to evaluate these cuts.

## The weighted balance

The [Lean local balance](../../../../../Lean/Screen/LocalEnergyBalance.lean)
(`OPH.LocalEnergyBalance.local_energy_balance`) uses the twenty-face
carrier. Here is the direct calculation on this weighted chart with
separate jumps. In units of χ = 1/108, use the same equal split of the
electric square. Let C be signed face incidence, z = b/(3A) on each
face of weight A, and n its number of boundary edges. Then

    u_f = ½ Σ_{e∈∂f} E_e² + 9A_f z_f² − z_f (CE)_f
        = ½ Σ_{e∈∂f} (E_e − C_fe z_f)² + (9A_f − n/2) z_f².

The construction has n ≤ 6A_f. Summing on a closed chart gives the
[free invariant](rail_work.md) divided by χ. A free write has
9A(z′−z) = −CE and E′−E = Cᵀz′. The magnetic and mixed terms together
change by −z′_f [C(E+E′)]_f. Adding the electric change leaves exactly
minus the sum of the outward currents

    s_fe = (E_e + E′_e) C_fe (z′_f + z′_g)/2,

where g is the twin. They cancel in pairs inside every cut. A separate
booking E → E+j at fixed z adds Σ j_e(E_e+j_e/2−C_fe z_f) to this face.
Thus storage change plus outward flow integrated over both free writes
counts each booking once if the region contains both sides of each
firing contact. The same calculation on booked-minus-blank fields
returns the [difference energy](return_work.md).

## A single link from one side

BK separates 3 and 7. DL separates 8 and 7. A region covering both
sides of BK also includes one side of DL. To separate the contacts use
the storage-plus-flow answer L_f on the outer face f=3 or 8, whose only
firing edge is e. The twin's share on that edge differs by the mixed
term. With j on the first booking, −j on the second,

    W_e/χ = 2 L_f + C_fe j_e (z₁f + z₁7 − z₂f − z₂7).

Here C_fe j_e = −3 on both outer faces. The twin readings already
enter the flux. The answers agree with the separate endpoint comparison
−j_e(E_return−E_launch) and the [material ratios](paired_work.md).

| Trial | L₃ | L₇ | L₈ | W_BK/χ | W_DL/χ | Total W/χ |
|---|---:|---:|---:|---:|---:|---:|
| I | 44/27 | −61/27 | −64/27 | 3 | −6 | −3 |
| II | 79/27 | 31/27 | −29/27 | 6 | −3 | 3 |

## Which references matter?

The separate storage and flow entries use calibrated fields. The total
can use electric displays with stable additive offsets h_e, opposite
on reversing orientation. Keep z anchored by the magnetic zero at launch.
In a free step the offset adds (z_f+z′_f)(Ch)_f to the computed balance
by substitution. The two booking biases cancel. Subtract the sum over
the region of

    (z₀f + 2z₁f + z₂f) [9A_f(z₁f−z₀f) + (C E_display,0)_f].

The bracket measures (Ch)_f from the first free step. Referencing each
electric reading to launch without this correction gives +2506/81 on
trial I. Subtracting 2749/81 restores −3. The same rule corrects trial
II. A drifting offset fails the test. Alternatively the endpoint work
uses only differences and the known bookings. These identities preserve
the chosen action normalization. They do not determine an absolute
energy conversion, a proper clock or a full stress tensor.
