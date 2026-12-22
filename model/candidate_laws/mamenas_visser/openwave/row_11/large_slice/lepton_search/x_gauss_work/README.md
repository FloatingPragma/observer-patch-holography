# Can the booked X crossings draw on an initial transverse field?

A unit mark has the same Coulomb energy at all twelve ports. The three booked X crossings therefore record no decrease in its Coulomb energy. A separately supplied transverse field with the same Gauss readings cancels the midpoint work on all three crossings. This gives a prepared X return with an unchanged material work store. [Executable](__main__.py) · [Exact receipt](receipt.json)

## Read the load and the work separately

Use the calibrated X specimen at owner 6,396,870 port 8, the clear receivers at ports 9 and 1, and the archived services on their common face. The 1,000-sweep replay checks 1,488 original booking bits and 240 terminal bits. The sweeps 1 and 2 schedules turn the face in opposite orders. The held sweep 1,000 repeats the forward hop timing at a different set of posted signs. Keep all posted actions and use the supplied retained link and X-tag comparisons on their original parity words. The field comparison uses the existing finite Ampère step of 1/4 model time unit and one independently calibrated marked-load unit. Its field clock and energy normalizations are supplied. [Tagged route](../persistent_x_loop/README.md) · [Coulomb charge comparison](../electron_spin_charge.md) · [Reciprocal work control](../x_hop_reciprocity/README.md)

For each before and after appointment reconstruct the zero-circulation Coulomb field from the measured twelve loads, using the same uniform −1/12 background. The exact electric energy of the Coulomb field is **7/72** at every possible location of the one mark. Each measured seam displacement has boundary equal to the observed change of load. The Coulomb midpoint pairing with that displacement is exactly the difference of the two Coulomb energies, hence zero. Independently subtract the Coulomb vector from the full electric reading. The remainder has zero Gauss boundary and is orthogonal to the subtracted gradient. Its midpoint pairing accounts for all the measured field work. The executable checks this on every appointment, including waiting steps, against the change in staggered field energy. [Finite Gauss ambiguity](../../../../../../../../Lean/Screen/DiscreteGauss.lean) · [Finite hopping-work identity](../../../../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean)

| Sweep and retained route | Cold midpoint work on the three crossings | Midpoint work with the common transverse launch |
| --- | --- | --- |
| 1, 8 → 1 → 9 → 8 | 0.31666667, 0.46875000, 0.50515228 | 0, 0, 0 |
| 2, 8 → 9 → 1 → 8 | 0.31666667, 0.38032634, 0.59357594 | 0, 0, 0 |
| 1,000, 8 → 9 → 1 → 8 | 0.31666667, 0.38032634, 0.59357594 | 0, 0, 0 |

## Test a shared launch with its own field readout

Prepare the same initial signed divergence-free electric field for both directions, with the initial magnetic field zero. Commission the launch by propagating independent zero-current electric references to the six commissioning bookings on sweeps 1 and 2. Their midpoint readings give six independent linear constraints on the initial electric profile. Set each response to the opposite of the measured cold work. In the resulting exact linear system $M u=b$, the smallest-energy profile is $u=M^{T}(MM^{T})^{-1}b$. Any other matching profile differs by a vector in the kernel of $M$, orthogonal to this profile, so its initial energy is greater by half the squared norm of that difference. The minimum excess initial electric energy is **2.894937554341 model units** within this cold-magnetic preparation class. The receipt includes the thirty signed seam settings and their twenty oriented electric circulations. Those circulation readings resolve all nineteen Gauss-free directions on this cell, independently of the identical load readings.

On the held sweep keep the same electric settings. A supplied reciprocal two-arm comparison enforces equal total energy at each accepted crossing with an unchanged material store. The observers jointly read the three completed moves and the original X tag on **1/8** of starts. The Y arm completes the marked loop with the same probability and records zero X tags. The cold, half-amplitude, and opposite-phase arms have strictly positive first-hop work and give zero completed X returns through this comparison. Launching the same field one booking early also gives nonzero first-hop work and zero completed X returns. Parking the mark gives zero work with the field cold or supplied. These are exact model comparisons including refusals. The held archive tests different posting outcomes at the same hop timing. The deliberately mistimed arm tests the timing dependence.

The transverse preload is a prepared field contribution. Its interference with the sourced field changes the signed midpoint work. Neither a mechanical energy debit by the carrier nor a native transverse field is thereby observed. An independent electric circulation and timing read on a native X launch would distinguish the prepared work mechanism from the Coulomb-only alternative. The native source and physical energy conversion remain open.

From the RER root, replay without changing the receipt.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_gauss_work
~~~
