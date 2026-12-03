# Row 2 · Reciprocal field work and a forward charge echo

The registered field evolution updates signed seam and face readings. The registered matter comparison returns two vacancies from vacant inputs at every incoming flux. That explains the empty-receiver result. Two tests pursue different ways to measure energy. [Native empty-receiver records](../vacuum_reference/README.md)

## Forward echo on a native charged birth

The LDC WebAssembly replay authenticates a Level 202 rank-20 birth at offsets **1597173417–1597173422**. It follows its lower charged branch on fresh booked replicas of the six enrolled gateways around **1597173417, 1597173419, 1597173416, 1597173460, 1597173463, 1597173462**. Three fixed colour references match the Gauss budget. The camera supplies the birth and the wiring. The later controlled books and field steps belong to the experiment. Only this face and the fixed compensation tree are active in the comparison. [Replay and terminal records](charge-echo.json)

- Equal-length clockwise and counterclockwise paths have the same final material and cut readings. Every rim flux still differs by one unit of charge. A matter-only interference reader loses its phase contrast when the field retains that difference.
- A route and its exact reverse restore the field when free field propagation is parked. A single free field step at turnaround leaves both a magnetic record and a nonzero residual on all six seams. The restored enclosed charge alone misses the residual.
- Two different **forward** itineraries can give the same complete terminal field. At six successive field steps, apply signed travels $(2,-2,2,-2,2,-2)$ and $(-1,2,-1,1,-2,1)$ along the rim. The tag travels 12 or 8 gateways and returns to the same observer. Every rim reading agrees at $112/729$ thirds of $e$, the magnetic face reading agrees at $406/243$, and the held reference links agree. The penultimate field records differ. There are no inverse field steps.

To see the cancellation, let $x$ be the sum of electric readings along the oriented face. After a routing contribution, one step maps $(x,B)$ by
$M=\begin{pmatrix}1/3&2\\-1/3&1\end{pmatrix}$.
The difference of the six-tick current sequences has polynomial $(3-4z+3z^2)(1-z^3)$. It vanishes at $M$. Final charge equality fixes the flux difference to a circulation and the vanishing sum fixes that circulation to zero. The shorter schedules $(-2,2,0,-2,2)$ and $(1,-2,0,2,-1)$ give an **eight-hop and six-hop echo in five forward ticks**, with common rim readings $26/243$ and face reading $-88/81$ in thirds of $e$. Their difference polynomial is $(3-4z+3z^2)(z^2-1)$. The exact proof works for arbitrary common initial $(x,B)$ and common transported charge. In the declared class of zero-winding schedules with at most two same-direction hops per tick, five ticks is minimal. Any shorter nonzero integer difference polynomial with zero winding would have to contain $(3z^2-4z+3)(z-1)$, whose coefficient magnitudes reach seven. The schedules allow a difference of at most four. [Finite echo proof](ForwardEcho.lean)

In the joint terminal model, a supplied relative phase of $0,\pi/2,-\pi/2,\pi$ is recovered by the two calibrated pointer quadratures when the complete terminal records coincide. Keeping one extra copy of the path bit makes both pointers flat. The compiled LDC gate supplies the actual reciprocal updates. Coherent choice of route, absence of a copied intermediate route label and the terminal path interference are additional instrument conditions. Phase in this control is supplied. [WebAssembly route and pointer check](charge_echo.mjs)

For a rest-energy measurement, survey both routes between the same preparation and reunion with independent observer clocks and range records on matched replicas. Keep these calibrations separate from the interference run. If the tag realizes OPH's proper-time action, the part of the conditional fringe remaining after the measured gauge and guide phases is $-E_0(\tau_A-\tau_B)/\hbar$. Once the first duration calibrates the slope, reserve another independently surveyed duration, swap the arms and keep an equal-duration control. The counts of field ticks and gateway crossings do not determine those proper times. The current booked stock updates supply no free proper-time phase. This experiment establishes a field and charge closure for a same-tag reader. [Proper-time action](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366) · [Earlier vacancy interference and duration hypotheses](../VACANCY_INTERFEROMETER.md)

## Opening an adjacent face marks the charged route

The rank-49 birth on the radius-7,904 camera gives an independent charged preparation on a six-seam rim. Run the five- and six-tick calendars above with one, two or three adjacent faces active. Both echoes close on one face. Opening one neighbor distinguishes the calendars on all 11 electric seams of the two faces, despite identical terminal matter words. Opening both neighbors distinguishes them on all 16 seams. The three terminal magnetic differences for the five-tick test are $191/2187$, $-124/243$ and $191/2187$ in thirds of the charge unit. A neutral tag leaves equal field words on all three faces. [Native route replays and magnetic differences](multiface-echo.json)

This distinction holds for any two different equal-duration calendars on these two- and three-face apertures when each tick permits zero, one or two consecutive hops in a single direction on the same rim. Start at the first differing tick with a common field and charge preparation. Normalize each route's electric current by three and let $v_n$ be the face sums of the difference. With $K=C^TC$, the magnetic differences satisfy $B_n=(2I-K/9)B_{n-1}-B_{n-2}-v_n$. Thus $9^{n-1}B_n$ is integral and equals $(-K)^{n-1}(-v_1)$ modulo nine. Later integer drives drop out of this congruence. Enumerating all 120 ordered first-move pairs on each aperture and following each finite residue orbit to its first repeat excludes the zero vector. A forward wait of any finite length therefore leaves route information in the sharp magnetic word. The magnitude can depend on the wait. An out-and-back before a single curl step is a control outside the monotone-per-tick class. [All-duration certificate](multiface_echo.py) · [Common-prefix and retracing tests](test_multiface_echo.py)

## Observer readout on the authenticated rim

The source observer at offset 1597173417 reads the charge again at reunion. Its observed birth at rank 20 selects the preparation. Each path repeats the five-step calendar once, twice or three times. Before each field step the current holder and its rim neighbour run the ordinary completed comparison. The holder still reads the charged single, the neighbouring aperture reads vacancy and the seam flux is unchanged. Every quiet material coefficient and every booked exchange coefficient returned by the compiled gate is +1. The two branches finish with the same material, electric and magnetic words on the enrolled apparatus. [Observer and gate receipt](observer-phase.json)

| Field steps per arm | Booked exchanges in the two arms | Quiet comparisons per arm | Ideal reunion positive probabilities, X and Y |
| ---: | ---: | ---: | ---: |
| 5 | 8 and 6 | 5 | 1 and 1/2 |
| 10 | 16 and 12 | 10 | 1 and 1/2 |
| 15 | 24 and 18 | 15 | 1 and 1/2 |

The native program executes the two arms separately. The table gives exact probabilities computed for an ideal coherent selector and reunion detector, using the phase-free lift of the sharp field updates. A supplied quarter-turn on one arm changes those probabilities to $(1/2,1)$. An unread copy of the route label or differing terminal field words gives $(1/2,1/2)$. Coherent launch and erasure or readout of the booking-controller's path information are conditions of the ideal instrument. Matching terminal fields establishes the field part of that condition. A tagged phase acquisition would have to realize the instrument on the same preparation.

As an apparatus control, let the booking controller add $\pi/4$ to the arm's phase per booking. The excess booking counts 2, 4 and 6 give relative phases $i,-1,-i$ with the same sharp charge and field records. That control obeys the doubling relation through its counted bookings. To distinguish this contribution from an elapsed-duration rate, vary the independently surveyed dwell at fixed bookings and vary the bookings at matched durations. Retain the reversed-arm and guide controls.

On the three checksum-verified Level 202 cuts, all six rim addresses lie in the reporting core. Each of their clock records has the unacquired values 255 and 65,535 for both exposure words. The same two adjacent clock controls return real exposure comparisons in each cut. One is a booked comparison from 1597173418 into rim observer 1597173419. The second is from 1597173492 to 1597173495. These are separate booked trials with raw and corrected exposures 98 and 182 in units of $\pi/6$. The three cuts overlap and repeat these same acquisitions. The route-specific duration contrast remains unmeasured, so the experiment leaves the rest-energy anchor open. [Aperture clock records](observer-clock-aperture.json) · [Native clock fields](../../../coupled/row_schema.json)

From the RER directory, replay the simulator and check the saved clock coverage against the verified external archive.

```sh
row=model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
node "$row/charge_echo.mjs" ../large-defect-collider --verify-observer-readout
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.clock_aperture "$archive" --verify
```

## Independently read a reference clock at fixed bookings

On matched copies we added a reference clock on a disjoint enrolled hexagon in the same authenticated Level 202 camera. Its first station is 1597173418. The six clock seams start at one oriented electric charge third and the clock face has zero magnetism. The clock has no shared station with the charged route or its reference tree. At launch and return, a reference observer reads one oriented seam and the face magnetism, $(e,b)$. A separate decoder uses $b'=b-2e$ and $e'=e+b'/3$ to recover the clock difference from those two readings. The tag route and booking count are outside that decoder. The clock and the charged aperture both advance on the declared apparatus schedule. The clock therefore dates the matched copies in field-clock units. [Clock words and route records](timed-routes.json)

Withhold one comparison on the separate reference clock while both charged arms run the same five-step schedule. The two reference readers decode four and five units from different field words. Both charge returns give the same records. This control checks that the decoder reads the clock aperture rather than copying either route's step count.

The fixed-booking pair has the identical eight-exchange itinerary in both copies. One waits at the source before departure for five more reference clock units. During that dwell the tag stays at its aperture and the field circulation stays zero. In the matched-clock pair, both reference clocks read five units and the copies make eight and six exchanges. Every reunion in the table returns the charged response to the source and produces matching terminal charge and field records in its own pair.

| Comparison | Difference in measured reference clock units | Difference in booked exchanges | Predicted phase with a supplied quarter-turn per five clock units | Predicted phase with a supplied quarter-turn per two bookings |
| --- | ---: | ---: | ---: | ---: |
| Fixed bookings | 5 | 0 | $i$ | 1 |
| Matched clock | 0 | 2 | 1 | $i$ |
| Both varied | 5 | 2 | $i$ | $i$ |
| Reserved dwell | 10 | 2 | $-1$ | $i$ |
| Reversed fixed-booking comparison | −5 | 0 | $-i$ | 1 |

The two native arms were replayed separately. Both material coefficients are +1 in every panel. The supplied coherent-selector model with a phase-free field lift predicts X and Y positive probabilities of $1$ and $1/2$ in each panel. The last two columns are sensitivity controls. They show how a phase reader can distinguish a dwell response from a booking response with a single calibration and a reserved comparison. The reference clock reads its own elapsed units. The separate same-charge staged preparation supplies route-local elapsed readings. Point launch at the source formation mouth supplies a phase relative to another orbital component of that charge. [Route clocks](#compare-observer-clocks-along-the-two-charged-histories) · [Undriven phase readout](#measure-a-phase-acquired-by-the-tagged-charge)

The isolated charge face also has a local ranging control. Start two copies at the same aperture on the rim. Hold the tag on one and book a transfer across the chosen seam on the other. Compare their first forward field-step readings. Both preparations obey Gauss's equation. For all six choices of source seam, the electric difference is $+8/3$ on that seam and $-1/3$ on every other seam, with a face magnetic difference of $-1$, in charge-thirds units. Both adjacent and opposite seams respond on the first field step. A range survey needs a signal or chart that gives distinct distance readings. [Six matched launch comparisons](timed-routes.json)

Verify the clock decoder and the recorded crossed comparisons from the RER directory.

```sh
node model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange/charge_echo.mjs ../large-defect-collider --verify-timed-routes
```

## Reunite the two alternatives of one native birth

Leave the rank-20 repair unheralded at **1597173417–1597173422**. Condition only on
the shared collar coin. The actual compiled write has two terms of amplitudes
$+1/2$ and $-1/2$ for each coin. In one term the upper weak stock is at the first
station and the lower at the second. In the other term the endpoints are exchanged.
The first station reads forming-link flux $0$ and $-3$ in charge thirds respectively.
The signed flux changes with the matter, so both terms have the same Gauss residual.

Book the stock leaving the first station, independent of its weak sign. The same
route runs in both alternatives. The lower component travels in one and the upper
in the other, while the second station retains the partner. The forward calendar
$(3,-7,7,-3)$ makes **20 bookings in four field steps**. Its zero-net-winding
polynomial is $(3-4z+3z^2)(1-z)$. The terminal electric and magnetic readings agree
for both charges by the finite echo identity. At the common return the left and
right stocks again occupy their original stations. All six rim readings and the
face reading are zero in both alternatives. The held colour-reference links agree.
Only the two stocks and their forming link distinguish the terminal basis readings.
[Four-step echo identity](ForwardEcho.lean) · [Native reunion receipt](joint-birth-clock.json)

The separate field clock yields **4, 9 and 14** elapsed units when five or ten
quiet comparisons are added before departure. Each arm reads the same elapsed units
within a panel. Apply the stock sign effects jointly with the forming link in the
common Gauss sector. The crossed $XY$ and $YX$ effects resolve the imaginary
quadrature. In the phase-free lift of the field steps, both coins at all three dwells
give $\langle XX,XY,YX,YY,ZZ\rangle=(-1,0,0,-1,-1)$. The modeled detector recovers the
native birth sign. A supplied relative quarter-turn changes the expectations to
$(0,+1,-1,0,-1)$. Leaving the forming link unread removes both transverse
quadratures. Permuting the route to $(3,-7,-3,7)$ keeps all 20 bookings and the
same clock reading. It leaves six charged-branch rim words of $40/9$ and a
magnetic word of $10/3$, versus zero for the neutral branch, and removes the
transverse signal when that field is unread. Intermediate field words are diagnostics
on matched replays. Recording those words in the interference run would disclose
the alternative. The joint detector probabilities are computed with the declared
field lift and joint effect. The field clock supplies apparatus time.
[Joint sign effect](../../row_04/flux_phase.py) · [Field-lift ambiguity on the released pair](https://github.com/FloatingPragma/observer-patch-holography/blob/9ce61465d/model/candidate_laws/reciprocal_seam/openwave/row_04/RELEASED_PHASE.md)

An independent replay reconstructs the field histories from the Python law and
calculates the correlations from the sign-effect matrices. For a driven control,
apply the calibrated port-10 command to the returning stock and retain the total
weak-pair charge class without resolving the two endpoint charges. A signed
$\pi/6$ exposure retains 0.981485 of the preparations and gives conditional
$XX=-0.901226$, $XY=\pm0.433349$. Reversing the command reverses $XY$. The
discarded outcomes are included in the retention rate. This measures sensitivity
to a booked port drive in the model. [Independent detector audit](joint_birth_audit.py)

Even if observers establish the proper durations $\tau_S,\tau_P$ and the
additive rest action on the same two histories, the action difference is
$(E_L-E_U)(\tau_S-\tau_P)$. The pair contains one lower and one upper in each
history. Shifting both rest energies by the same amount therefore preserves all
these phase comparisons, including ones at unequal proper durations. The
charged rest energy above vacancy needs an independent upper-to-vacancy energy
in the same units in addition to the resolved lower-to-upper gap. The
direct-work route can measure those differences without a proper-time reader.
[Paired phase theorem](PairedPhaseReference.lean) · [Independent reference requirement](../vacuum_reference/README.md#the-missing-comparison-on-the-candidate)

## Reunite two histories of the same charged stock

Prepare the original lower at **1597149965** with the neutral partner at
**1597149967**. Use the verified ordinary vacancy service at **1597149962**.
The intermediate material write gives two equally weighted alternatives
of the *same* lower tag. One leaves it at the source and one transfers
it to the vacancy. Jointly dress the two terms with directed seam changes
0 and +3 thirds so that each local charge budget closes. The two branch
columns include the service coin and the contrast record. The completed
quiet operation is available in the native kernel. Access to the
intermediate write and its electric adjoint is a commissioned instrument.
[Staging source](../README.md#relative-phase-during-the-native-weakvacancy-contact) · [Final-law station records](staged-clock-aperture.json)

Enrol the six-face cycle through the vacant receiver, leaving the source
and held partner outside the face. After the staged write, book the same
signed calendar $(3,-7,7,-3)$ for both alternatives. It moves the lower
stock 20 times when it is at the receiver and exchanges vacancies when
the lower remains at the source. The controller uses one calendar in
both cases. In four forward face steps both rim fields close to zero
and the two staged-link words are restored to 0 and +3. The joint
adjoint addresses those words and returns the charge to the original
blank input on the bright outcome. No intermediate charge or route
reading is retained in the modeled interference run.
[Field echo identity](ForwardEcho.lean#L27) · [Exact staging and reunion](staged_echo.py)

| Common appointments read on the disjoint clock | Phase-free blank probabilities, X and Y | Supplied relative quarter-turn |
| ---: | ---: | ---: |
| 4 | 1, 1/2 | 1/2, 1 |
| 9 | 1, 1/2 | 1/2, 1 |
| 14 | 1, 1/2 | 1/2, 1 |

The Python replay checks orthogonality of all 49 lifted blank-input
columns. The independent LDC replay verifies 17 reporting owners and
compares 320 native exchanges, 248 quiet contacts and the full terminal
stock, field and clock words. The reordered calendar $(3,-7,-3,7)$ keeps the 20 bookings and
the four clock units. It leaves six rim words of $40/9$ and one magnetic
word of $10/3$ on the moving arm. Leaving that field unread removes both
transverse contrasts, as does retaining a separate copy of the stage
coin. The detector probabilities use the phase-free field lift. The
independent field clock reads common apparatus appointments.
[Complete records and controls](staged-echo.json) · [Compiled replay](verify_staged_echo.mjs)

Both histories carry the same lower stock. To time them, calibrate the
route clocks on shared reference events before comparing the arms. Use
matched timing preparations so that a timing record cannot disclose the
route during the phase measurement. Observers identify the common departure
and reunion and record how far each calibrated clock advanced along its
assigned history. Fitting the clock rates to make the two route readings
agree at reunion would erase the quantity this experiment seeks.

If that comparison establishes a nonzero proper-time difference and
observers isolate the tagged stock's rest action, the calibrated action difference is
$E_0(\tau_{\rm move}-\tau_{\rm park})$, with the sign set by the
phase convention. A shift of the one-stock rest energy changes this
reading. A first contrast fixes the slope, which predicts the action
at a withheld clock contrast. The drive phase, electromagnetic phase and
winding of the readout need independent controls. In the phase replay above,
one disjoint clock dates three appointment settings. The route-local timing
copies below supply the separate observer comparisons.
[Same-tag implication and held-out comparison](PairedPhaseReference.lean#L43) · [OPH proper-time action](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean#L366)

## Compare observer clocks along the two charged histories

Observer 1597149965 prepares the same lower charge on matched sharp timing
copies of the radius-3,000 Level 202 camera. In one copy it keeps the charge.
In the other, observer 1597149962 receives it and the six rim observers
exchange it 20 times. At each transfer the two ends identify the same
completed exchange, and the receiver verifies the enclosed charge.
Observers read the two histories separately. Fresh coherent copies supply
the phase controls. The release is `20261203-electric-seams-v1`, manifest
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
[Clock records, detector counts and controls](observer-route-clocks.json) · [Compiled charge and USB archive verification](verify_staged_echo.mjs)

The seven station observers each read their own two-frequency material hand.
Two shared reference events set their relative rates. A third checks them
before the charge departs. The receiver's hand runs at twice the source
rate. The readout recovers that factor from the reference counts. During
custody, a station records its own clock at handover and subtracts the
reading at receipt. The sender keeps custody through the completion of the
exchange. Summing these local differences in source-clock units gives the
moving history's elapsed reading. The source observer makes one start-to-end
comparison for the parked history.

| Added dwell appointments | Moving station clocks, in source pulses | Parked source clock, in source pulses | Moving local field clock, in face appointments | Parked local field clock, in face appointments |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 24 | 24 | 4 | 4 |
| 5 | 29 | 29 | 9 | 9 |
| 10 | 34 | 34 | 14 | 14 |

The material hands receive one source-unit exposure per booked exchange and
one per face appointment. Staging and reunion add zero exposure. For the
first moving history the six rim observers contribute 4, 4, 6, 6, 2 and 2
pulses in rim order. Their records contain 1,048,576 simulated port-zero
trials per quadrature. Every decoded interval admits one integer reading
on the declared 0–40 local-pulse menu, with simultaneous 99% coverage
conditional on the timing preparation and detector model. Giving observer
1597150008 an extra pulse at its first face appointment during custody gives
**25 versus 24**. Giving the same extra pulse to observer 1597150011 at
that appointment gives **24 versus 24**. [Station clocks and custody reader](observer_route_clocks.py)

The field clocks operate on two enrolled hexagons, one containing the
source and one containing the moving rim. At each read the holder compares
its local outward flux and the magnetic reading inferred from its own
seam's change on a face update. Matched seeded and unseeded copies remove
the charge current from the clock reading. Marking just one face changes
only that face's clock signal. Each of the 20 handoffs reads zero advance
before the next face appointment. Delaying the moving copy's final read by
one appointment yields a one-unit difference with that later endpoint.
[Local flux measurements and calibration](route_field_clocks.py)

A third comparison carries a commissioned neutral clock with the same
sharp charge. Its computed local quadratures recover 24, 29 and 34 pulses
with continuous drive on both histories. Turning its drive off during the
20 transfers gives 4, 9 and 14 pulses on the moving copy. These controls
identify which differences the observers can resolve. In the ordinary
matched panels every clock comparison gives zero moving-minus-parked
difference for its declared coupling. The phase acquisitions below measure
a same-stock orbital gap and the effect of the guide. Identifying a rest
action in this route comparison requires a phase that responds to a
nonzero clock difference for the tagged histories. [Carried hand and transfer control](carried_route_clock.py) · [Rest-action implication](PairedPhaseReference.lean#L43)

Run the following from the RER root. The first command also reads the
indexed source records on My Passport. The second reproduces all three
clock instruments and the simulated detector counts.

```sh
node model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange/verify_staged_echo.mjs
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.observer_route_clocks --verify
```

## Measure a phase acquired by the tagged charge

The source observer measured a relative orbital phase advance of
**6.509 ± 0.056 radians** in nine appointments of an independent clock
on a fresh Level 202 simulation. The held partner selects the charged
lower stock at its original formation mouth, port 10 of observer
1597149965. Its enclosing cut reads −1. The 30 internal guide contacts
stay open for the hold. The charge starts at that port and evolves with
no addressed phase pulse. The original partner stays in custody throughout.
[Source, clock words and detector counts](tag-phase.json) · [Point-launch acquisition](orbital_charge_phase.py)

At each stop, two fresh analyzer settings compare the uniform orbital
component with the slow component bright at the launch port. Every trial
contributes a plus, minus or outside reading. The point launch places
two thirds of the probability outside those two components. A separate
observer reads the electric and magnetic words on its own clock face.
In this apparatus each face appointment supplies π/6 of guide exposure.
The 0-to-4 clock interval gives **1.38117 radians per unit of guide
exposure**, with simultaneous 99% interval **[1.35450, 1.40784]**.
The fitted rate predicts five reserved phase readings at appointments
5 through 9. The largest central discrepancy is under 0.006 radians.
The finite chamber bandwidth resolves the winding between successive reads.
With the guide parked, the clock continues to advance and all three
phase readings agree with zero within their bounds. [Occupied chamber generator](../../../../../experiments/joined_seam/replay.py#L249) · [Orbital readout and held-out comparisons](orbital_charge_phase.py)

Two further comparisons identify what these phase readers resolve.

* **Quiet repairs.** The source and the vacant receiver hold the two
  electrically dressed alternatives of the same charge. Their joint
  return detector compares them after ordinary completed quiet services.
  Only the disjoint clock face advances. At the reserved 14-appointment
  read the phase change modulo a full turn is **+0.00074 ± 0.01165**
  radians on one formation coin and **−0.00124 ± 0.01165** on the other,
  at simultaneous 99% coverage. Reversing the service imbalance retains
  the null. The detector resolves a positive or negative quarter-turn
  supplied on only one alternative. Reading which site held the charge
  removes the interference. [Quiet repair and signed controls](quiet_charge_phase.py)
* **Guide against guide.** The boundary preparation makes the same
  uniform orbital at either site and the joint detector reunites the
  alternatives. A source guide with one active contact per port gives
  **8.024 ± 0.362** radians per unit of guide exposure against a parked
  receiver. Five active contacts per port give **40.034 ± 0.362**.
  Exchanging the active and parked chambers gives **−40.022 ± 0.362**.
  With both chambers fully open the rate is **0.030 ± 0.362**.
  Each independent clock appointment supplies π/96 of guide exposure
  in this protocol. The rates use the receiver amplitude relative to
  the source amplitude, and the bounds are simultaneous at 99% within
  the six guide comparisons. [Guide settings, counts and reserved reads](tag_phase.py)

The first measurement resolves an orbital energy difference of the same
tagged charge. The second set of measurements resolves a change in
energy due to the occupied guide contacts. Both alternatives contain
the tag for the same exposure. Adding a common energy to the tag
rotates both amplitudes equally and preserves every reunion probability.
An inferred vacuum-referenced rest energy therefore needs an observer
comparison that distinguishes such a shift. The coverage statements are
conditional on the specified simulated detector banks in each experiment.
[Common-phase theorem](../native_mass_identifiability/NativeMassIdentifiability.lean#L11) · [Independent energy reference](../vacuum_reference/README.md)

From the RER root, verify the source against My Passport and reproduce the phase records.

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
node model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange/verify_staged_echo.mjs
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.tag_phase --archive "$archive" --verify
```

## Weigh the original charge against a vacancy

The charged stock at the original formation mouth gives a mean **42.5
exchange units above vacancy** on the full chamber meter. This experiment
starts with the lower charge at observer 1597149965, port 10, and the
original upper at 1597149967. The source compares its occupied and emptied
chamber on matched preparations. The receiving observer 1597149962 has
an independently verified vacant input. The same 30 internal contacts stay
open for the occupied and vacant meter settings. The source keeps all
four energy outcomes of the original point launch. [Source, vacancy, all line counts and transfers](chamber-loading.json) · [Spectral and local meters](vacancy_spectrum.py)

At each internal contact the observers read squared load contrast and odd
exchange parity on separate copies. Five contacts meet the occupied port.
Each contributes eight units of contrast energy and a mean half unit of
odd exchange energy. Empty contacts contribute zero. The local meter reads
**42.5024 ± 0.0068**. An independent spectral analyzer reads **42.5013 ±
0.0109** with lines at 40, 41.381966, 43 and 43.618034. Their exact weights
are 1/12, 1/4, 5/12 and 1/4. The lowest line occupies a uniform orbital.
The original tag has variance 1.25 in squared exchange units. An occupied
chamber with all contacts parked and the vacant chamber both give zero on
this meter. The bounds refer to simulated detector repetitions on the
specified apparatus.

The second native charge forms independently at observer 1597173462.
The two component supports lie 51 enrolled links apart in the camera.
The joint experiment isolates both chambers. The single-charge line counts
predict the ten joint probabilities by convolution before the joint
detector is opened. The held-out mean is **85.0008 ± 0.0218**. The largest
joint probability discrepancy is 0.000953, inside the simultaneous
comparison bound of 0.0151. The separate two-chamber comparison tests the
additivity of the contact energy in this isolated apparatus.

### Deliver the same charge into a calibrated bank

With the chambers parked, 84 full exchange gates carry all twelve source
orbitals through the actual gateway and give an invertible map on the
two chambers. The original point exits at source mouth 1, arrives at
receiver mouth 2 and returns to its original mouth in the inverse test.
The original partner stays in custody. At a balanced circulation the
outward seam flux changes from −3/2 to +3/2 charge thirds and the
quadratic field energy stays exactly 37/36 in its own units. Two controls
change the field energy by +1/2 and −1/2. The balanced reading eliminates
that contribution without a conversion between electrical and chamber
energy units. [Transfer, indexed source records and field balance](charge_delivery.py)

The bank with one active contact per port measures **8.5004 ± 0.0488**
units above its vacancy. The source and bank seam counts give **34.0022 ±
0.1579** units of mean switching work out on delivery. A separate
two-setting interference pointer compares the intact charge delivered
after source evolution with the intact charge evolved at the destination.
The sine reading near zero exposure independently gives **34.050 ± 0.543**.
The inverse gives **−33.796 ± 0.543**. Applying four extra energy units to
the bank in the pointer control gives **29.932 ± 0.599**, in agreement with
30. Each pointer bound includes the finite-step error and simultaneous 99%
counting uncertainty within the pointer bank. These measurements compare
mean contact energies. [Independent switching pointer](chamber_loading.py)

### What the readings determine

Let the four numbers be the charged energy above vacancy at the source
and bank, each with contacts open and parked. The two local switches
and the balanced delivery give three differences. The finite theorem
proves that two assignments give these same three readings **if and only
if all four numbers differ by one common constant**. For example, the
source-open, source-parked, bank-open and bank-parked assignments
(42.5, 0, 8.5, 0) and (50.5, 8, 16.5, 8) both give the exact readings
(42.5, 8.5, 34). The vacant assignment is zero in both cases. The local
spectral meter measures its declared contact operator in either case.
The broader native record theorem shows why a common shift per conserved
load also preserves the sharp records, work balances and equal-exposure
interference. [Loading comparison and exact ambiguity](ChamberLoading.lean) · [Native record theorem](../native_mass_identifiability/NativeMassIdentifiability.lean)

An independent absolute reading of the **parked bank's occupied-minus-vacant
energy** would fix that constant. If the reading were $b$ exchange units,
the open source mean would be $34 + 8.5 + b$. The parked contact detector
displays zero for both contents because all its terms are switched off.
The model results here determine the chamber energy and the exact remaining
ambiguity of the intrinsic rest-energy interpretation.

From the RER root, reproduce the records and check the theorem.

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.chamber_loading --archive "$archive" --verify
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/energy_exchange/ChamberLoading.lean)
```

## Three tests of the parked receiver

Can a second observer establish the energy cost of placing the original tagged charge at the receiver with its normal contacts switched off? These experiments use receiver **1597149962**, source **1597149965** and herald **1597149967** on final-law `level202-r3000`. The release manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each is a fresh simulated preparation on the enrolled geometry. With the USB archive supplied, the replay checks the two directed records of every used seam against the material files. The absorber and clock each use 20 seams and 19 observers. The particle–hole comparison uses 19 seams and 18 observers. [Observer counts, clock words, controls and manifest](parked-reference.json) · [Archive verification](charge_delivery.py)

| Comparison | What the observers established | Sensitivity check |
| --- | --- | --- |
| Neutral absorption | A calibrated neutral excitation accompanies transfer of the tagged stock from the parked receiver back to the source. The source-minus-receiver difference with both chambers parked lies in **[−0.0210, +0.0210] exchange units**. | A **+0.25** shift applied only to the absorber is recovered in **[0.2211, 0.2789]**. All eleven held-out comparisons across the three scans agree with their predicted probability ranges. [Absorber and fit](parked_absorber.py) |
| Near and reference clocks | Delivery changes the first outward-field increment from **1 to 4/3**. The two observers read the same frequency ratio, **1**, with the receiver vacant and occupied. | Halving the local field step gives a ratio of **0.48883**. Two closed circulations reproduce all nine displays at both clocks while the receiver stays vacant. The separate enclosure still distinguishes the two preparations. [Field words and fresh observer journal](parked_clock_response.py) |
| Particle and hole | Transfer from a filled donor reference to an empty receiver leaves one hole and one particle. Each rail has one active contact. Their measured **combined contact energy is 17.00007 ± 0.00479 exchange units**. The transfer reverses and preserves the electric field energy at the balanced flux. | Assigning the particle and hole **8.5 and 8.5**, or **12.5 and 4.5**, gives the same total and every tested transition probability. When the contacts are parked, the combined contribution of these two assignments is zero. [Particle–hole preparation and full-menu symmetry test](parked_conjugates.py) |

The absorber intervals have simultaneous 99% counting coverage across its three scans on the declared differential-energy window of −1 to +1. The pair bound has separate simultaneous 99% counting coverage across its meter readings. Each uses the stated simulated coupling and calibration. In the clock test, the rate comes from three measured field increments and predicts five further recurrence checks. The fresh six-observer journal also reports that the bank received the stock. Its causal interval counts are **2, 5, 7** for either occupancy. Holding one seam gives **2, 4, 6**. Turning any such clock response into a rest energy requires a calibrated implication from the matter source to the measured clock comparison on this construction. [Observer clock hypotheses](../../../CLOCKS.md) · [Source-count calibration](../../../../../../Lean/Time/SourceCountClock.lean)

There is a simple joint check. Add any amount to each occupied single-stock assignment and subtract the same amount from the cost of removing one stock from the filled donor. The original switch readings, both absorption frequencies relative to the donor, the particle–hole sum and the clock displays all agree. Even granting the parked pair sum as an independent energy reading, the five energies admit one undetermined number. This statement applies to these preparations and detectors. [Joint reading matrix and replay](parked_reference.py) · [Finite theorem `parked_energy_any_value`](ChamberLoading.lean)

The pair comparison gives a specific way to close the missing premise. If the two disturbances were shown to have equal addition and removal energies against one physical reference, their measured sum would fix each to half that sum. The matched binary contacts alone have that symmetry. The seven-stock repair distinguishes the strict vacancy–double input. Its one-site projector contains the vacancy and double and excludes the sharp lower. No on-site product unitary preserving that guard can exchange vacancy and lower, and the executable checks all 5,040 stock permutations. A collective conjugate could have a different construction. The donor hole in this experiment is defined against an occupied rail. Separate nonnegative addition and removal costs against one common vacuum would also suffice at zero total. The measurements establish neither condition. [Conditional finite implications](ChamberLoading.lean) · [Particle paper](../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex) · [Charge-conjugation theorem and its hypotheses](../../../../../../Lean/Dynamics/ChargeConjugation.lean)

Reproduce the archived receipt from the RER root with the `archive` path given above.

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.parked_reference --archive "$archive" --verify
```

## Field energy can be debited in a supplied reciprocal coupling

Use the independently authenticated six-gateway field face at vacant receiver **1569405421**. The gauge-balanced output is a co-located weak doublet and its dual in the contracted singlet. The supplied oscillator interpolation of the uncoupled field agrees with the registered forward update at each step of length $h=1/3$. In the experimental variant, one term $gE^2 X$ connects vacancy to the singlet. The derivative of that same term adds a reciprocal field response to the magnetic update. The mean energy $F+\Delta P_\mathrm{pair}+gE^2\langle X\rangle$ is conserved in the coupled model, where $F$ is the staggered field energy and $\Delta$ is the synthetic pair gap. [Model, covariance and numerical controls](sealed.py)

At the largest demonstrated conversion stop the field reading falls from **8** to **4.906487** with pair-click probability **0.883861**, recovering the supplied joint gap **3.5**. The no-feedback control gives pair clicks while the field energy stays fixed. The disconnected control remains vacant. A separate fixed-tick acquisition uses 524,288 simulated outcomes per occupancy and interaction bank. Tick 4 recovers the two supplied gap cases. Its inferred gaps and the tick-12 occupancy and interaction banks predict the independently held field readings at tick 12. The two propagation methods agree within the reported precision. This is a supplied semiclassical joint mean-energy balance. Individual sharp-run energy balance, a native creation event and separated daughter energies are outside the result. [Sealed field and detector records](sealed.json)

## Separate a joint energy using an independent motion comparison

A pair at rest gives only $S=R_1+R_2$. If observers also measure the total $F_p$ at opposed momenta $\pm p$ and each member realizes the same Lorentz shell, a second independent reading fixes
$$
(R_1-R_2)^2= F_p^2 \left(1-\frac{4c^2p^2}{F_p^2-S^2}\right).
$$
The faster charge-tagged member at that momentum has the smaller rest energy. The recipe needs the aggregate work ledgers, an independent momentum scale and the ordering of station arrivals. It needs no assumption of particle–antiparticle energy equality or independently assigned compensator mass. After assigning 511 keV to the charged member, a different momentum gives a held-out aggregate energy. Exact synthetic fixtures distinguish equal and unequal energies with the same rest total and pass the held-out check. Neither the same-tag physical momentum nor the two-member energy shell has yet been demonstrated on this Level 202 interface. [Finite inversion](PairEnergy.lean) · [Exact detector fixtures](pair-energy.json)

**Row 2 status.** The staged same-charge reunion resolves the supplied phase control on the one-face apparatus. The adjacent-face release retains a distinguishing route record for the classified calendars, so recovering the same tag's phase there requires a joint field read, a matched adjoint, or a separately tested route. A rest-energy assignment still needs an independently surveyed proper-duration contrast and a free rest-phase response on the calibrated source. The earlier paired reunion reads a splitting and also needs an independent vacant-reference energy. The field-powered pair route supplies a coupled work-balance control and still requires native conversion and a way to allocate the joint energy. [Row 2 evidence](../README.md) · [Matched-adjoint phase test](../../row_04/RELEASED_PHASE.md)

## Replay

From the RER checkout with the sibling LDC checkout:

```sh
row=model/candidate_laws/reciprocal_seam/openwave/row_02
node "$row/energy_exchange/charge_echo.mjs" ../large-defect-collider
node "$row/energy_exchange/charge_echo.mjs" ../large-defect-collider --verify-joint-birth-clock
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.joint_birth_audit
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.staged_echo --verify
node "$row/energy_exchange/verify_staged_echo.mjs"
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.multiface_echo --verify
python3 -B "$row/energy_exchange/sealed.py" \
  ../large-defect-collider/docs/LSS/data/player-electric/row9.json \
  "$row/vacuum_reference/native.json"
python3 -B "$row/energy_exchange/pair_energy.py" --verify
(cd Lean && lake env lean -DwarningAsError=true "../$row/energy_exchange/ForwardEcho.lean" &&
  lake env lean -DwarningAsError=true "../$row/energy_exchange/PairedPhaseReference.lean" &&
  lake env lean -DwarningAsError=true "../$row/energy_exchange/PairEnergy.lean")
```
