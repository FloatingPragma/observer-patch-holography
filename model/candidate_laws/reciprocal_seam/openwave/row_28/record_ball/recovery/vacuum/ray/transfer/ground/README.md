# Does the field ground hide the pulse?

[Two complementary visits](../../../../../../horizon_response/normalization/pulse/pair/README.md) restore the joint signs when the field stays parked between them. A fresh field gives the same return rate and a different correlation.

**The two receivers can recover the signed pulse on the undisturbed
flight.** They need one extra phase setting and a matched blank. A
separate five-comparison echo gives an actual dark blank and weak
arrival probability **0.190917** on a transfer, even for an unknown
initial field. This stronger test drives the field during flight. The
reaction reaches the source.

[Replay](read.py) · [Frequencies and exact programme](record.json) ·
[Checks](test_ground.py) · [Starting apparatus and clocks](../README.md)

Use Level 202 run `level202-r3000`, release `20261203-electric-seams-v1`,
manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The archive supplies the aperture, enrolments, loads, shot-zero currents
and sharp readings. Everything below is a simulated follow-up. Use
[the declared c2–c5 construction](../../../../../../../../SPEC.md)
on the closed 27-face aperture. Keep the strict source record at
1597173417–1597173422 in charge thirds. An observer can compare it
with the final order at j and the home colours of observer 0.

## First let the wave travel freely

Repeat the [terminal comparison](../README.md) with a quarter turn
between the two order alternatives. The antipodal pair 1,2 leaves R
fixed and gives W phase i. The script checks both signs in the exact
port frame. For the two settings write r₀,r₁ for weak arrival rates
per original trial, counting all three home inputs. The paired
observer can compute

    z = (1 − 6r₀) + i(6r₁ − 1) = ⟨exp(2iE/27)⟩.

Only the R input at j splits. The other two remain in place for
either phase. Compare each live trial ensemble with its matched
blank having only the transfer on 71 omitted. Free evolution is linear
and a sharp current translates the electric distribution. Thus

    ΔE = (27/2) arg(z_live / z_blank)

on the principal interval |ΔE| < 27π/2 whenever the blank has nonzero
contrast. The same unknown offset and distribution are allowed in both
preparations. A changed offset can mimic the signal. This is the
[two-component comparison](../../../../../capacitor/echo/reference/README.md)
on the actual home-loss reader.

For the displaced c5 ground let C be oriented seam by face incidence,
and diagonalize CᵀC in orthonormal columns Vₗ with eigenvalues λₗ.
The [ground variance](../../../../../../../row_26/catalogue_source/broadcast/NOTE.md)
in the [catalogue modes](../../../../../../../../particles/observer_census/free_modes/photon/echo.py)
is

    σⱼ² = 9 Σₗ (CVₗ)ⱼ² / √(λₗ − λₗ²/36).
    |z| = exp(−2σⱼ²/729).

An independent Gaussian integral checks both arrival rates. The
following values use zero static offset on the receiving seam.

| Receiver | Blank contrast | r₀ blank | r₀ live | Signed shift inferred |
|---|---:|---:|---:|---:|
| Near, contact 51 at 2 | 0.988787 | 0.001868892 | 0.001869512 | −1/27 |
| Far, contact 1 at 3 | 0.988644 | 0.001892644 | 0.001892651 | +1/243 |

Here (r₀ live − r₀ blank)/|z| gives the sharp prediction
sin²(ΔE/27)/3. On both arms the loss is confined to home A by the
[reference check](../README.md#what-forces-the-line). The subtraction
is an ensemble comparison. A single weak arrival can occur on the
blank. On both clock contacts 54 and 0 the corresponding row of C is
zero. Their c5 variance is zero. With the registered zero initial
reading and all five single-stock outcomes the [two local hands](../README.md#what-dates-the-two-tests)
retain their calibration. A different fixed longitudinal reading
would require a fresh clock calibration.

## A physical rejection with a dark blank

Use the same colour reference and the same T splitter, now on
j = 1597150785 and the neighbouring lower weak stock at 1597150796.
Park this home link outside the aperture. The two orders carry +1 and
−3 in opposite assignments. Preserve their coherence until applying
T again and recording whether W arrived at j.

One tour writes ±4 around an enrolled hexagon. Route the two labels by
endpoint transpositions to adjacent corners. Exchange them directly,
then exchange them back by transposing along the other five edges.
Every stock returns. The recorded field keeps the circulation with
sign set by the order. Repeat as required, then undo the routes.
The script checks every rim, both signs, all intermediate stock
identities and all flux changes. All 307 protected addresses in the
survey are excluded, including all strict formation endpoints.

Let qₜ be an integer list of turns. Before each free step write
±4Cqₜ. After that step undo the tours. The magnetic factor commutes
with the translation. Conjugating the electric factor
exp(−i‖E‖²/108) gives a common scalar and opposite phases
∓(4/54) qₜᵀCᵀE. In the interaction picture the E's are the freely
evolved readings including the sharp launches. Any two linear field
readings have a scalar commutator. An added seam-linear phase with
Cᵀa = 0 vanishes on every driven circulation. Combining their exponential
operators adds only a common phase because both signs reverse
together. Hence the two arms differ by twice

    α = (4/54) Σₜ qₜᵀ CᵀEₜ

up to choice of arm order. No product of incompatible measured
electric samples is required. The apparatus keeps the order coherent.
It never resolves the field along the way.

### Why five comparisons suffice

The pulse enters at offset 0. Negative offsets denote three
preparation steps relative to this release. Put S = 18I − CᵀC,
M = S/9 and rₜ = CᵀEₜ. A free background satisfies
rₜ₊₁ + rₜ₋₁ = M rₜ. Choose the oriented face coordinates

    x = e₆ − e₉
    y = −23x + e₁₁ − e₁₆ − e₂₆
    q₋₃ = q₁ = 81x
    q₋₂ = q₀ = 9y
    q₋₁ = 162x − S(Sx + y).

The adjacent sum around −1 is M r₋₁ and the outer sum is
(M² − 2I)r₋₁. Substitution cancels the background exactly.
The weights satisfy the incidence constraint that none of these
tours touch protected addresses. The integer replay pulls the whole
expression back to every initial electric and magnetic component.
All coefficients vanish. Both branch displacements also close
separately at count 2.

A launch J at zero instead adds J to E₀ and
(I − CCᵀ/9)J to E₁. For the six strict currents on 7,31,71,114,130,163
the summed weights are exactly **0,0,18,0,0,0**. Thus α is zero
on every blank and −4 for the −3 transfer, on all 64 openings.
The weak arrival rate is sin²(α)/3, without sorting by the launch.
The active loss is diag(sin²(α),0)/2 and the [odd click](../../../detector/README.md)
is zero. Mixing b and j independently gives 0.020503 odd probability
at unchanged loss. A distinguishing record of the split order makes
both blank and live weak rates 1/6.

For an echo ending at 1, four or fewer consecutive step slots cannot
do this with purely linear turn exposures orthogonal to the source and
cancellation for every free input. Pad with zeros to use offsets −2
through 1. The coefficient of the arbitrary free r₀ is
q₀ + Mq₁ − q₋₂. It must vanish because C has full column rank and
r₋₁,r₀ are independent initial data. The exact rank check repeatedly
removes faces with a seam that has only one remaining incidence. The launch coefficient is then
(q₋₂ − q₁)ᵀCᵀJ = 0. The minimum concerns step slots in this class.
It gives no minimum number of exchanges.

## What the echo costs

The installed programme uses **53,304 full exchanges**, a maximum
temporary link shift of 1,168 thirds, phase coherence, three
preparation steps, continued records and parked booking times. It
assumes the [registered strict current](../../../../../../../../electric.py)
is independent of incoming flux, with all six shifts recorded.
The hands read two free steps after launch. This schedule supplies
no proper duration for the additional operations.

The active reader necessarily reacts on the source. Write u₀ for
the branch's electric displacement just before release, with positive
tour sign. If the drive closes at count 2, reversing its last step
gives u₁ = 0 and u₀ = −4CCᵀCq₁/9. Thus the launch contribution to
α is Jᵀu₀/54 when the tours avoid the source seam. The replay finds
**opposite shifts of 72 thirds on seam 71 at release**, although no
booking touches either endpoint. The quiet and active trials have
the same drive. The matched difference propagates freely. Only the
first experiment leaves the launch and transit undisturbed. Neither
comparison alone identifies a universal physical cone, the vacuum
stress of a region or a curvature in absolute units.

From RER run these checks. The optional `--mounted` argument takes
the release observations directory.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.transfer.ground
python3 -B -m "$p.read"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/vacuum/ray/transfer/ground
~~~
