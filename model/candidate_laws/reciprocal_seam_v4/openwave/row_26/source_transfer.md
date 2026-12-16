# Predicting radial release from three timed flights

**One sender can cancel an unknown common drift and recover the lapse
gradient, its Laplacian and six radial release predictions.**
Three terminal comparisons are minimal among these six spokes for
unknown common drift. An extra tag during each flight reduces this to
two spokes and allows different drifts. The source counts exist.
The independently calibrated flights remain a test.

[Decoder](source_transfer.py) · [Targets and controls](source_transfer.json) ·
[Rank and tests](test_source_transfer.py) · [Echo survey](radar_clock.md)

## 2b · Two intervals on one clock

Use the seven markers 12356XY on entry 1235, Level 202 r13952, release
`20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Keep the [shared slots](survey_marks.md), static metric
\(N^2(-dt^2+g_{opt})\), uniform flat blank and step r of the echo survey.
Set light speed one and measure the six relative clock slopes
nᵢ = δ log(Nᵢ/N₂) as there. Stations may shift between static settings.

On separate copies holder 2 (1370901768) sends to **1, 3 and X**. Reserve
the flight reading M_Y at Y. Its endpoint rate nY enters the calibration.
On 2's clock take L, half the prompt light round trip, and P, the
interval from emitting a slower mark until receiving a light tag of its
landing. Subtract independently calibrated latencies. Require reciprocal
light propagation. Then T=P−L is the outward flight duration in sender
units. No synchronized starts are needed. Require a straight constant
speed blank, v=L₀/T₀ strictly between zero and one. Compare the same
endpoints in both arms. Write mᵢ for the chord mean of n.

* **Free mark.** Assume conserved energy per rest mass
  \(E=(N/N_2)/\sqrt{1-v_{loc}^2}\) along each flight, with the same
  launch drift e=δ log E across directions. A static timelike geodesic
  has this property. Then \(\delta\log v_{loc}=(1-v^2)(e-n)/v^2\). In
  \(T=\int dL/v_{loc}\) with optical length in sender units, the first-order length change is
  the light-path change. Both paths are straight on the blank and have
  the same endpoint motions. Consequently the sender alone obtains

      Mᵢ = v²/(1−v) δ log(P/L) = mᵢ−e.

* **Carried clock.** Alternatively record its elapsed τ from emission
  to arrival, with common fractional gain drift d. Allow arbitrary
  smooth changes to speed and trajectory. Put
  \(\tau=\int (N/N_2)\sqrt{1-v_{loc}^2}\,dt_2\) before gain, using
  the sender's static time \(t_2\). Differentiating
  about constant v gives δ log τ = mᵢ+d + (δ log T−v² δ log L)/(1−v²).
  Thus no free-motion law is needed to infer

      Mᵢ = δ log(τ/P) + v/(1−v) δ log(L/P) = mᵢ+d.

Keep speed, launch and gain calibrations independent of the predicted
pull. The second instrument can check the first by comparing differences
between directions. One common offset per instrument cancels.

## What is determined

Use a quadratic lapse slope n(x)=l(x)+Q(x) relative to 2. Let lᵢ be
its linear part evaluated at marker i. Since 6mᵢ=2nᵢ+lᵢ, put
wᵢ=6Mᵢ−2nᵢ. In the [measured layout](tip_gradient.md),
X=3−Y, 5=3+Y−1, 6=3+Y−2·1 as vectors. Expanding the quadratic gives

    lY = w₃−wX
    l₁ = lY + n₁ − n₆/2 + n₅ − n₃ − nY + nX/2
    l₃ = l₁ + w₃−w₁,      dn at 2 = (−lY,−l₁,−l₃)
    held M_Y = (lY + 2nY + w₁ − l₁)/6.

The decoder's `gradient` gives these covector components. Apply G⁻¹
to obtain the gradient vector in the unit-step slot metric.

Use Q₁=n₁−l₁ and Q₃=n₃−l₃ in the [two-chord identity](RadarClock.lean)
to recover Λ=r²Δn. For coordinates (a,b,c) the only missed quadratic
is proportional to b(c−a). Its trace in the reference Gram vanishes
and it vanishes on each surveyed spoke. The exact rank test checks
all 15 choices of two spokes. The second timing difference is essential
when the common drift is unknown. On the six endpoint rates and two
means, a rational span containing the trace would contain its separate
rational and √5 rows. None does.

If static observers release a body from rest and it follows timelike
geodesics, predict the change in its initial **outward** acceleration
relative to each local station, projected along the spoke. In the blank
unit direction with step r it is

    r δaᵢ = (lᵢ−2nᵢ)/√(xᵢᵀ G xᵢ).

This uses −grad log N at the endpoint. At the centre, Λ measures
minus the divergence of that acceleration times r². A positive Λ
alone does not fix the sign along every direction or a radial law
outside this local expansion.

## Two flights with different launch energies

On each of **21 and 23**, have 2 send one extra light pulse at time A
after launching the free mark. Record its prompt reflection off the
moving mark at time B on 2's clock. Require the same trajectory through
landing, no recoil, selection or unaccounted latency. The reflection event
has radar time T*=(B+A)/2 and optical distance L*=(B−A)/2. Choose A
to intercept at blank fraction x=L*₀/L₀. The actual fraction can move.
Subtract the early from the final free-mark comparison,

    D = v²/(1−v²) δ log[(T/L)/(T*/L*)]
    D − (1−x)nᵢ/2 = (1−x)(2x−1) Qᵢ/6.

Indeed the partial mean is x lᵢ/2+x² Qᵢ/3. The change of fraction enters
only at higher order on this uniform blank. The launch term cancels
on each flight separately. At x=1/4 the residual is −Qᵢ/16. An error
ε in D and ζ in nᵢ costs at most 16ε+6ζ in Qᵢ at fixed blank x,v.
Use the same two-chord identity above. The [controlled replay](source_transfer.py)
solves for the intersection with launch drifts +.13 and −.17, recovering
Λ within 3·10⁻⁶. **A halfway intercept is blind.** This tests a partial
time of flight, unlike a [local clock at the midpoint](tip_gradient.md).

Even all terminal free-mark comparisons in the [34-holder extract](tip_gradient.md)
can miss the distinction. The hidden ℓ(ℓ+1) has mean zero on a same-plane
line and −1/6 on each of the 289 cross-plane chords in either direction.
An orientation-dependent launch drift +1/6 on the crossings alone in
a flat geometry duplicates the terminal free-mark readings. A carried
clock with independently verified common gain drift separates the two
cases by comparing crossing and same-plane means. Crossing directions
are transverse to the planes, so this assignment needs no range input.
No registered tip lies strictly inside a straight crossing. The actual
[colour return](../row_27/tree_reply.md) reaches 1 on the sending write
9 and returns at 12. For 3 the writes are 8 and 11. There is no recorded
reflection from the mark in flight. This leaves a physical moving
reflector or an independent launch calibration to establish.

## 2a → 2b · A signed target from separate trials

On the [neutral crossing](crossing_bit.md) take the binary answer of
holders 2 and 3 before B. High minus low gives δS=ln(19/11) δp to first
order. F and R each predict δp=1/6144 on the stated scales, placing the
exchange differently at identical total and unchanged guide pressure.
Physical three-dimensional pressure is a [separate question](profile_area.md).

At a static flat blank the spatial scalar variation S₃ gives
δGₙₙ=S₃/2 and the lapse gives δRicₙₙ=Λ/r² in the unit normal frame.
Thus unchanged spatial stress trace under a common Einstein response
requires **r² S₃ = 4Λ**. Test this relation with the full optical survey
using S₃=δScal_opt−4Λ/r². For the leading fixed-volume term
δA=−2πr⁴ S₃/15, stationarity δS+ηδA=0 then requires

    η r² Λ = 15 δS/(8π).

These are separate premises. The nominal target is +5.30915·10⁻⁵
on both F and R. The [simulated counts](crossing_bit.json) give
[4.565,6.141] and [4.723,6.300] in units 10⁻⁵, rounded outward with
the simultaneous 99% counting allowance. With the same positive η
and matched r, the held R/F ratio is in [.769,1.380]. The ratio
eliminates the strength. Predicting its absolute value still requires
independent units and η. Selecting the binary register, transferring
the same source to a physical region and controlling the small-ball
and linearization remainders all remain necessary.

## Checks that can fail

* In supplied timing controls at v=.6, e=.07 or d=−.03, both readers
  recover Λ within 2·10⁻⁶ and the withheld Y mean within 10⁻⁸.
  The [hidden slope](radar_clock.md) ℓ(ℓ+1) gives Λ=30+12√5 with
  the same endpoint rates and optical changes as the moving flat control.
  Direction-dependent timing bias −1/6 on 1,3,Y and zero on X in a
  flat geometry duplicates those
  readings, including Y. Check isotropy independently. With v fixed
  on the blank, free-mark timing errors enter with gain v²/(1−v)
  on δ log(P/L). Errors ε on each nᵢ and ζ on each Mᵢ cost at most
  442ε+769ζ on Λ and 1.5ε+ζ on the held prediction.
* The [registered visitor replies](../row_27/tree_reply.md) give
  gaps 3,3,6,3 at 1,3,X,Y on all eight arms. The required straight
  blank ratios are 1,1,1.70130,1. A second sender also excludes a
  repair by station offsets under the stated additive model. Enrolling
  that visitor changes the neutral experiment. Its reply and the
  independent [source detector](fringe_source.md) do not yet provide
  the two calibrated flights. No geometry is inferred from an assigned
  clock or from the simulated source alone. The [joint three-stop clock](thermal_transfer.md)
  cannot implement even a single native sweep on that window.

Run from RER with
`.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.source_transfer`.
