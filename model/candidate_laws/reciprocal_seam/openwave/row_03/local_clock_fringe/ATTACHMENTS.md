# Which time and energy did the Level 202 fringe measure?

The same tagged stock passed two comparisons. A second local oscillator
reproduced the elapsed readings used for the fringe. A separate battery
scan recovered the chamber energies of 8 and 9 in the apparatus’s units.
The tested echoes fail the flat radar calibration, and the work readings
leave an additive stock energy relative to physical vacuum unresolved.
**OW-03 remains open.** [Raw readings and controls](attachments.json)

## Compare different clocks on the same local intervals

The tag comes from strict formation 1597149965–1597149967. The later
rank-2 weak–vacancy operation stages it coherently at 1597149965 and
1597149962. Its original partner is retained. Each local observer has
two matched phase meters, using the slow and fast modes of the native
12-port cell. Both are timed between the beginning and end of that
station’s hold. Their angular rates in booked exposure are
$(5-\sqrt5)/2$ and $(5+\sqrt5)/2$. The two stations begin at different
phases. The decoder differences start and end phases on each station
before comparing their elapsed readings. It receives only counts and
the known oscillator calibrations. Evolution of the two probe modes
is computed on the full native cell. A small phase window specifies
the unambiguous branch.

In the first unequal waiting comparison, the faster oscillators read
a difference of **0.22004** and **0.22007** in the respective even and
odd holding runs. On the even run the slower hands give 0.51083 and
0.28908 elapsed exposures, and the faster hands give 0.50997 and
0.28993. For individual elapsed readings the simultaneous 99%
half-widths are 0.00812 and 0.00311 exposure units. The phase intervals
inferred using the fast hands put the reunion rates at
**[7.7697, 8.2357]** and **[8.7430, 9.2654]** radians per exposure
unit. Swapping the two waits reverses the fringe, while equal waits
give zero phase. Both oscillator implementations are part of a
commissioned apparatus on the registered source. [Full fringe
instrument](README.md) · [Paired clock and phase counts](attachments.json)

## Test whether a separate echo attaches the timing to proper duration

On each of the exact same two Level 202 stations, replay an addressed
request and return along each of the three reciprocally enrolled
gateways. Compose the same relay through the station between its
neighbours. Keep the turnaround in the event records. The shorter
echoes take three relay ticks, and the neighbour-to-neighbour echoes
take five, both including one tick at the reflector. The authenticated
neighbour lists also exclude a one-hop route between any such pair.

Interpreted as straight round-trip light readings in a single flat
stationary frame, these would be three unit distances from the
observer and three mutual distances of two. For the three
vectors $x_i$ from the observer, flat spatial geometry gives

```math
\sum_{i<j}|x_i-x_j|^2=3\sum_i|x_i|^2-\left|\sum_i x_i\right|^2\leq9.
```

The proposed radar ranges give 12 at both stations. The contradiction
is independent of the time scale or number of flat spatial dimensions.
Those received ticks measure the relay path and its serviced
contacts. Matching the local phase hands supplies elapsed booked
exposure, and this relay cannot attach that exposure to the assumed
flat timelike histories. A curved geometry or a different optical
signal would need its own comparison.
[Proper-time calibration and its unit-timelike premise](../../../../../../Lean/Time/ProperTimeCalibration.lean#L43)

## Read the chamber energy with an independent battery scan

On separately prepared copies, compare squared load contrast and odd
exchange parity at the two holding ports. The empty comparison gives
zero on both. The even stock gives unit contrast and zero odd parity.
The odd stock gives unit contrast and unit odd parity. Repeated sharp
readings give the same occupation distributions and zero link current
in the declared chamber. The energy given by these two native
generator terms is 8 and 9 above its evacuated rail. This stationarity
belongs to the holding aperture.

Independently, prepare the battery down and try the same capture
coupling at each integer battery gap from 1 to 12. The coupling and
exposure remain fixed across the scan. On a hit, observers read the
same stock in the parked store and the battery raised. All misses are
retained in the receipt. Starting with the even or odd rail, all
16,777,216 starts passed at gaps 8 and 9 respectively. No detuned
bank gave more than four hits. Direct matrix propagation agrees with
the analytic transition probabilities. At either peak the switching
work is zero. The parked store is an explicit reference of the
commissioned apparatus, whose Hamiltonian in the relative scan is
set to zero. The work and fringe comparisons use the same selected
modes and archived tag on matched preparations.

Shift the energy by $\lambda$ for each conserved load throughout the
closed apparatus. The rail and the parked store then both shift
by $\lambda$. The closed transfer raises the battery by the same
amount at the same settings, and both arms of a closed-lab interference
cycle acquire the same extra phase. The simulated records are
identical for assignments 8, 12 or 15 to the even occupied rail above a
blank, with respective parked-stock energies 0, 4 or 7. The contrast
and parity meter reports the specified terms of the chamber
Hamiltonian. It cannot price the conserved-load offset. Therefore the
measured operational energy agrees with the phase rate in this
apparatus, while a vacuum-referenced rest energy for the released
excitation remains unidentified.
[Native additive-energy obstruction](../../row_02/native_mass_identifiability/README.md)

## Replay

From the RER root:

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.local_clock_fringe.attachments
```

Pass `--material /path/to/level202-r3000/material` to authenticate the
Level 202 files and re-extract the station records. The bundled
compact receipt suffices to reproduce the measurement banks and the
echo computation.
