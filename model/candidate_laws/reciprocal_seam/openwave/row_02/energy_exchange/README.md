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

## Field energy can be debited in a supplied reciprocal coupling

Use the independently authenticated six-gateway field face at vacant receiver **1569405421**. The gauge-balanced output is a co-located weak doublet and its dual in the contracted singlet. The supplied oscillator interpolation of the uncoupled field agrees with the registered forward update at each step of length $h=1/3$. In the experimental variant, one term $gE^2 X$ connects vacancy to the singlet. The derivative of that same term adds a reciprocal field response to the magnetic update. The mean energy $F+\Delta P_\mathrm{pair}+gE^2\langle X\rangle$ is conserved in the coupled model, where $F$ is the staggered field energy and $\Delta$ is the synthetic pair gap. [Model, covariance and numerical controls](sealed.py)

At the largest demonstrated conversion stop the field reading falls from **8** to **4.906487** with pair-click probability **0.883861**, recovering the supplied joint gap **3.5**. The no-feedback control gives pair clicks while the field energy stays fixed. The disconnected control remains vacant. A separate fixed-tick acquisition uses 524,288 simulated outcomes per occupancy and interaction bank. Tick 4 recovers the two supplied gap cases. Its inferred gaps and the tick-12 occupancy and interaction banks predict the independently held field readings at tick 12. The two propagation methods agree within the reported precision. This is a supplied semiclassical joint mean-energy balance. Individual sharp-run energy balance, a native creation event and separated daughter energies are outside the result. [Sealed field and detector records](sealed.json)

## Separate a joint energy using an independent motion comparison

A pair at rest gives only $S=R_1+R_2$. If observers also measure the total $F_p$ at opposed momenta $\pm p$ and each member realizes the same Lorentz shell, a second independent reading fixes
$$
(R_1-R_2)^2= F_p^2 \left(1-\frac{4c^2p^2}{F_p^2-S^2}\right).
$$
The faster charge-tagged member at that momentum has the smaller rest energy. The recipe needs the aggregate work ledgers, an independent momentum scale and the ordering of station arrivals. It needs no assumption of particle–antiparticle energy equality or independently assigned compensator mass. After assigning 511 keV to the charged member, a different momentum gives a held-out aggregate energy. Exact synthetic fixtures distinguish equal and unequal energies with the same rest total and pass the held-out check. Neither the same-tag physical momentum nor the two-member energy shell has yet been demonstrated on this Level 202 interface. [Finite inversion](PairEnergy.lean) · [Exact detector fixtures](pair-energy.json)

**Row 2 status.** The charged birth supports an interference control on the one-face apparatus. On the adjacent-face release a measurement of the same tag's phase needs a joint field read, a matched adjoint, or a separately tested route outside the classified calendars. An independent proper-duration contrast and a physical rest-phase response at the calibrated source are separate premises. The field-powered pair experiment supplies a coupled work-balance control and requires its own native conversion and allocation of pair energy. [Row 2 evidence](../README.md) · [Matched-adjoint phase test](../../row_04/RELEASED_PHASE.md)

## Replay

From the RER checkout with the sibling LDC checkout:

```sh
row=model/candidate_laws/reciprocal_seam/openwave/row_02
node "$row/energy_exchange/charge_echo.mjs" ../large-defect-collider
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.energy_exchange.multiface_echo --verify
python3 -B "$row/energy_exchange/sealed.py" \
  ../large-defect-collider/docs/LSS/data/player-electric/row9.json \
  "$row/vacuum_reference/native.json"
python3 -B "$row/energy_exchange/pair_energy.py" --verify
(cd Lean && lake env lean -DwarningAsError=true "../$row/energy_exchange/ForwardEcho.lean" &&
  lake env lean -DwarningAsError=true "../$row/energy_exchange/PairEnergy.lean")
```
