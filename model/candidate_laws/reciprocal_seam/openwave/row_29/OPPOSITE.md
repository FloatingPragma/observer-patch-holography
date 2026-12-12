# Two equal responses seen across the sphere

**Observer 55 can recover two independent directions of a send by observer 3, with exactly the same gain and timing.** Even that result has a scalar explanation. The sender changed how a charge travelled around three different loops. The experiment did not hold a measured propagation direction fixed while varying polarization.

## Withheld readings on the Level 202 candidate

On the radius 7,904 camera, ask the two ends of each seam to agree on the signed difference from a parked trial, oriented by increasing address. Repeat the [face 67 and face 75 sends](../../particles/observer_census/free_modes/photon/ROUTES.md) separately. Match by each receiver's free comparison count from release under the declared schedule. These counts do not determine physical speed.

Choose 103 of the 443 seams from geometry alone. At a boundary seam only one active loop contributes. Read its value with the appropriate sign. Step inward by the shortest chain of adjacent loops. Each new seam gives a signed sum of two loop values, one already known. Solve for the other. Use those numbers to predict the remaining 340 readings at the **same** appointment.

All 22,440 withheld comparisons agree exactly, including 8,610 nonzero differences for 67 and 8,378 for 75, from release through comparison 32 inclusive. Changing one withheld integer by one unit at the last comparison trips the check. At most four signed inputs enter any prediction. With absolute error ε per reading a residual above 5ε would reject the relation. This is a consistency test within a commissioned replay. It does not provide an independent observation of the sky.

Write C for signed seam by loop incidence. The reconstruction L satisfies LC = I exactly and uses only the selected rows. Thus 103 readings are minimal among linear readers recovering *arbitrary* loop amplitudes on this component. Fewer may suffice for restricted sends. The initial difference is a column of C times three. Every free electric increment is also in the image of C. The withheld comparison therefore holds at all subsequent appointments under that step. This argument concerns the released electric differences, with no assertion about every possible matter or quantum measurement.

[Reconstruction](../../particles/observer_census/free_modes/photon/held_seams.py) · [Selected endpoints and counts](../../particles/observer_census/free_modes/photon/held_seams.json)

## A control with two perfectly matched responses

Use the 80-owner Level 1 sphere with all gateways enrolled. Observer 3 sends the lower weak stock once around each adjacent hexagon in separate trials. Three colour references stay off all routes. The booked swaps restore the stock labels and leave three electric thirds around the rim relative to the parked copy. The reversed first circuit flips the sign. Stop all bookings. Each receiver records its three outward electric differences in slot order, divided by three. The other endpoint reads the opposite sign. The recorded enrollment at 3 has just two distinct adjacent faces. The three-loop control requires the explicitly commissioned enrollment.

Observer 55 is the unique farthest by gateway count (11). At comparison four, its first response matrix, with one column per send, is

    M / 6561,    M = [ 0  1 -1 ]
                     [ 1 -1  0 ]
                     [-1  0  1 ].

At every comparison t the matrix is g(t) M. Since MᵀM = 3I − 11ᵀ with 1 the all-ones vector, the equal mixture cancels and every unit contrast perpendicular to 1 gives the same length √3 |g(t)|. Two orthogonal contrasts remain orthogonal whenever visible. A squared projection on an analyzer at angle θ to the received contrast gives a cos²θ fraction. This is a calculation on combinations of readings from separate trials. It establishes neither a physical polarizer nor a single-photon detection probability.

Observer 53 shares a seam with 55. At four it reads

    [ 4175    0 -625 ]
    [    0 -625  625 ] / 45⁴.
    [-4175  625    0 ]

The shared row is the negative of 55's first. The other rows break equal gain. For each receiver compare the images of (1,−1,0) and (1,1,−2). Equal response requires orthogonality and squared lengths in ratio 1 to 3. All 78 stations other than 3 and 55 violate at least one condition by comparison 83. This challenges the inference from a single symmetric receiver. Unequal gains alone would not exclude physical light in an inhomogeneous medium.

## Why a scalar description suffices

Use one scalar f per face with E = C f in normalized units. With zero initial magnetic difference set f(−1) = f(0). The free update gives

    f(t+1) = 2 f(t) − f(t−1) − A⁻¹ Cᵀ C f(t) / 9.

Here A is the diagonal matrix of face corner counts divided by six. Multiplying by 45ᵗ makes every Level 1 comparison integral. Each column evolves by the same linear map on two consecutive 42-vectors. By Cayley–Hamilton each fixed linear relation between output entries follows forever if it holds at the first 84 samples. The exact check tests proportionality to M at 55 for all 84. The Collider's separate electric and magnetic update agrees within 10⁻¹² on all seams. The scalar description predicts the full pair at 55 and its breakdown next door.

This leaves the [row 29](README.md) requirement open for two transverse responses at one independently identified signed physical momentum. The [finite tangent result](TangentMode.lean) concerns the screen. The [Maxwell composition](../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) uses a physical mode as a premise. A successful observer reconstruction would have to identify that mode, demonstrate the transverse pair with a common bearing and exclude a longitudinal response. This control supplies no such identification. It leaves the [signed electric response](../../particles/observer_census/free_modes/photon/DIRECTION.md) intact.

## Replay

Release `20261203-electric-seams-v1`. Level 202 run manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Level 1 seed 2026120113, release level manifest `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, local run manifest `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The mounted and local archive SHA-256 agree. [Exact script](opposite.py) · [All first readings, unequal responses and gains in units of 45⁻ᵗ](opposite.json)

From the repository root with the Collider sibling and release mounted, run

    python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.opposite
    python3 -B model/candidate_laws/reciprocal_seam/particles/observer_census/free_modes/photon/held_seams.py
