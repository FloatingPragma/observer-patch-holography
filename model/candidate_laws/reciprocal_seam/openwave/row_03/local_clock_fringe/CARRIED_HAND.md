# Read a hand carried by the original tagged stock

The receiver can read a two-mode hand carried by the original stock
and verify its association with the untouched partner. The hand
advances during both holding intervals. The calibrated station
hands advance an additional 30 pulses during transport, while the
stock's carried phase returns unchanged across that transport word.
The matched stationary control gives the opposite phase at the
same station elapsed reading. [Compared reads and source digests](carried-hand.json)

## Which readings go into the comparison?

Use the same Level 202 formation 1597149965–1597149967 and the same
vacant peer 1597149962 as the [fringe experiment](README.md).
The archived native weak–vacancy contact has reciprocal bytes 1
and 4. On matched copies of the same strict birth, the staging
aperture selects the copy used to read the held or crossing
history. The original weak partner does not receive a launch pulse.
The added preparation encodes the traveling stock's clock in its
own orbital mode. An isolated port pair in each cell uses its
authentic gateway mouth and the first adjacent spare port in
port order. These are source ports 1 and 0 and receiver ports 2
and 3. All other ports in the commissioned chamber are parked.

The two orbitals are the symmetric and antisymmetric modes of the
same two-port exchange. A localized launch at the entrance gives
equal amplitudes for both. They accumulate a relative phase of
one radian per exposure unit while the isolated contact runs.
Local observers compare X and Y outcomes of the carried orbital
hand, with the local weak sign and the original partner's sign
on that same copy. On accepted arrivals all three aligned weak
axes give opposite signs. The mode-matched independent replacement
gives both equal and opposite signs. The archived birth and written
paths bind the source. The spatial hand, waits and intercell
transfer word are supplied comparisons on matched replicas.

The exact five-swap word transports both mode amplitudes through
the one authenticated gateway. The gateway is used twice at
different slots of the protocol. Park one amplitude at the
receiver while transferring the second, then restore their order
with a local swap. Each swap evolves the native isolated mixed
load generator for $\pi$. Its full action is a swap on the active
ports. Multiplying the matrices and independently multiplying
their permutations both give identical complex amplitudes on
the ordered pair of receiving ports. This preserves the tag's
hand coherence, including an arbitrary input superposition.

Both station clocks record start and end using the slow and
fast chip modes in quadrature. Each clock has a different initial
display, and the 45-entry decoder reads the end-minus-start pulse
count from the recorded signs. It uses the phase reference from
the [earlier calibration](ATTACHMENTS.md). A pulse is a booked
exposure of $\pi/6$. The timing controls run both local station
hands over the same replay interval. They do not use a common
spacetime coordinate.

## The same exposure can give two different carried readings

| Read on matched copies | Station A pulses | Station B pulses | Carried phase modulo $2\pi$, radians |
| --- | ---: | ---: | ---: |
| At launch | 0 | 0 | −0.00015 |
| Held at A | 2 | 2 | +1.04816 |
| Held, then received at B | 32 | 32 | +1.04769 |
| Received, then held at B | 35 | 35 | +2.61805 |
| Held at A through the same interval as the transfer arm | 32 | 32 | −2.09583 |

The simulated sign banks retain 1,048,576 starts per setting and
a simultaneous half-width below 0.0042 on the stock's signed
quadratures. The station decoder's union bound is stored in the
receipt. The transfer arm's observed cosine is +0.49966. The
stationary control gives −0.50145. The exact transfer leaves both
quadratures unchanged across its five swaps. A single unmodified
clock advancing throughout 32 booked pulses at the holding rate
would give the stationary control's opposite phase. The difference
is a half turn, so ambiguity about complete revolutions cannot
resolve it.

This is a direct failure of the identification of the station pulse
count with elapsed time measured by **this carried clock** across
the controlled transfer. The measured phase starts advancing again
under exchange at the receiver. A freely carried proper-time
reader would require a different source mechanism or a clock
attachment that supplies the corresponding Lorentz interval.
The experiment also leaves the independent energy above physical
vacuum open. OW-03 retains its current grade.
[Proper-time calibration theorem](../../../../../../Lean/Time/ProperTimeCalibration.lean#L43)

## Reproduce

From the RER root:

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.local_clock_fringe.carried_hand
```

Pass `--material /path/to/level202-r3000/material --ports /path/to/ports.u8`
to reauthenticate the original rows and the native mouth table.
