# What two observers would see in the two six-owner maps

**Send one marked signal, reflect it immediately and time its return on the sender’s own clock.** A second comparison has two beacons sight the same off-axis signal against a marked inward radial direction. The prediction concerns elapsed ticks and local bearings. A common calendar for separate observers is unnecessary.

Take the two smooth static descriptions of the 98 Level 202 events. The same spatial metric has proper radial distance $s$ and angular radius $S(s)=\sin(\sqrt K s)/\sqrt K$, with $K=5.74474822\times10^{-11}$ in inverse square chart-length units. Up to $s=1/2$, the two clock-rate functions are $N(s)=1$ and $N(s)=1+10^{-4}s^2$. The signal in this calculation is a null ray of each specified metric. The LDC electric mark has a separate measured transfer law. [Same six owners, boundary counts and chart certificate](../row_26/shell_mass/README.md)

| Observable | Uniform clock rate | Varying clock rate |
| --- | ---: | ---: |
| Nearby ticks per 40,000 central ticks | 40,000 | 40,001 |
| Central clock, radial out-and-back time | 1.00000000 | 0.99999167 |
| Beacon, off-axis bearing to radial marker (rad) | 0.7853981634 | 0.7854231634 |
| Beacon, off-axis out-and-back proper time | 1.41421356 | 1.41422535 |

Both reflectors are ideal, with zero turnaround time. Times use the chart length unit divided by the signal speed. For the radial flight the central clock reads $2\int_0^{1/2} ds/N(s)$, giving $1$ or $200\arctan(1/200)$. For the off-axis flight, place two beacons at $s=1/2$ a right angle apart about the centre. Each compares the ray bearing with its local radial marker. The measured endpoint angle obeys the static optical invariant $(S/N)\sin\psi$. Integrate the ray on the short inward arc, reflect it there at the second beacon, and return along that arc. The sender’s clock accumulates $N(1/2)$ times the round-trip coordinate duration. The replay checks both endpoint bearings through the invariant, and the uniform-clock return against the exact spherical chord. The two predicted local bearings differ by 25.0 microradians. The fitted chart has no surveyed beacons in this half-unit region. [Clock and bearing computation](light_clock_forecasts.py)

## What an actual receiver has recorded

On the Level 202 three-face electric apparatus the emitter is 1557806150. At seam 1557806884–1557806168 a positive-tag alarm shifts from appointment one to two under a source switch. Read the opposite tag and the background-only copy on matched preparations. Their combined probe reading arrives at appointment one in both preparations. Deliberately withholding the tag gives appointment two. The local signatures distinguish left from right. A physical sky angle and the attachment of this mark to either bulk null ray have yet to be verified. [Signed tags, clock controls and bearing heads](source_response/OPTICS.md)

In the spherical-dust comparison two stationary beacons at areal radius 12 are separated by 120 degrees. They sight the held ray against their radial markers. The first beacon clocks its reflected return and compares it with the empty-sphere experiment. The finite-distance bend is **0.08080650 rad** and the excess return is **0.50946964 proper-time units**. The ordinary clock calibration predicted both in advance of reading the held source, and a separate null integral reproduces the ray tracer. This measured example uses the dust shell action and its optical Hamiltonian. [Three optical preparations and held forecast](../row_26/four_routes/README.md#two-new-held-tests-on-the-working-ten-observer-source) · [Signal and clock replay](../row_26/four_routes/dust_light.py)

Run the following from the research checkout.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.light_clock_forecasts
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.optics --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_27.source_response.pulse_reader --verify
~~~
