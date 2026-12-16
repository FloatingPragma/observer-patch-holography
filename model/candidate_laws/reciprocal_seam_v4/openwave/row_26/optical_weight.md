# Time a cancelled field reply on the two sides of BK

**B and K see one unchanged material response, then a resolved change.**
This delay tests equality of the two local field coefficients on an active
launch. A second test uses only relative electric changes at K. It predicts
when a separate receiver should first detect the pulse.

[Readings](optical_weight.json) · [Replay](optical_weight.py) ·
[Controls and precision](test_optical_weight.py)

## 2a · Material readout on active copies alone

Use the [balanced pulse](balanced_signal.md) at Level 202 r3000, shot 0,
seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The wiring is archived. These are fresh simulated trials. Use colour 2
at B and the turn settings (t,u)=(n−1,−3n). Start with zero magnetic
flux. GA, CD, EH each transfer in two unmonitored visits. Count local
field writes from that release. On uninterrupted copies all three transfers
reverse after write 3, again at zero summed incident field cost each.
The appointments, exterior and alignment of the field records are supplied.

At each stop park the faces. On separate copies B (1597177784) and K
(1597177787) release BK alone for one visit. Ask whether K acquired the
positive stock (p) or the reciprocal exchange was odd (o). Terminate
each such copy and retain every outcome. Write 0 precedes the first
free field step. With k=χ/g from the [two DL calibrations](contact_transfer.md),

    r = (½−o)/p = k(½−E),       E = round(½−r/k).

Both terms of the material generator acquire the same factor under a
common exposure change, so r cancels it when p is nonzero. The comparison
requires the same price-to-exchange ratio and calibrated sign. Rounding
uses **independently checked integral handoffs** with the actual external
sums. It cannot decide the integrality of an unknown handoff.

| n | BK inferred at 0,1,2 | First two incident curls at 0 | Odd at 1 → 2 | Predicted and read BK at 3 |
|---:|---|---|---|---:|
| 1 | 4,4,3 | −21,−21 | .520624 → .514734 | 0 |
| −1 | −6,−6,−5 | −13,−13 | .461733 → .467609 | −2 |
| 0 | −1,−1,−1 | −17,−17 | .491159 → .491159 | undetermined, read −1 |

Each estimate before rounding moves by less than .32 for absolute errors
.001 per receiver rate and .0002 per DL rate. The test takes extrema
of the two ratios at the error-box corners with positive denominators.
These are design tolerances.

Let X,Y be the signed electric sums on the BK and KB faces. Write
Dᵢ=Eᵢ−Eᵢ₋₁, D₀=0. In the [field recurrence](../row_27/field_clock.md)
with common retention ρ and fixed coefficients for this launch,

    Dᵢ₊₁ = ρ Dᵢ − a₀ Xᵢ + a₁ Yᵢ,       a_f = h²/A_f.

The nonzero equal launch curls and D₁=0 force a₀=a₁. This uses no parked
arm. Then X₁−Y₁=9n and D₂=−n give a=1/9 for n=±1 even with ρ unknown.
Hold out D₃. The measured X₂−Y₂=18n and registered ρ=1 predict −3n.
For n=0 all three differences vanish, so that link cannot set the magnitude.
The curls here are separate exact electric comparisons. The unchanged first
reading is cancellation, not evidence of a longer flight.

## 2a · A timing prediction without shared gains

Now subtract a matched parked copy at n=1. This part **requires the same
linear field propagation on the two copies**. Each link takes the electric
increment per write, active minus parked. Let rₑ be its second increment
divided by its first. Each detector may have its own constant gain and
offset. Short IDs below omit 1597170000.

At K take L=7787→7785, R=7786→7787 and BK=7784→7787. The initial
jumps (+4,−4,+4) give first increments −4a₀, +4a₁ on L,R. With no charge
change at K the increment on BK equals L minus R. Thus

    a₁/a₀ = (r_BK−r_L)/(r_R−r_BK) = 1,
    (r_L,r_R,r_BK) = (1,7/6,13/12).

Equal time ratios would leave the quotient unidentified. For these readings
absolute errors of 10⁻⁵ per contrast increment in physical input units
bound the ratio error by .0025. The test checks the 64 corners. The
denominators stay separated from zero and each fractional expression
is monotone in each variable with the others fixed.

**Hold out 7783→7782.** Its first increment vanishes. Its second is
4a₅(a₁−a₀), hence zero. The third is 7/729. Raising a₀ and lowering a₁
by 10% each preserves BK's first increment but advances this reply to
write 2 with value −2/405. An absolute threshold .002 in calibrated units
distinguishes these fronts at .001 error. This skew is a changed-coefficient
control through the outward pulse only. No successful return is assumed
under the skew.

## Why the other two delayed replies help

Number the faces as in [the deposited patch replay](../row_29/released_wave.py).
Let z be the face contribution to an electric increment, so that a dart
reads z on its face minus z on its twin. At write 1 only faces 0,1,2,3,6,10
are driven, with z/4 equal to −a₀,a₁,a₂,a₃,−a₆,−a₁₀. At write 2,

    z′_f = (1+ρ−degree_f a_f) z_f + a_f Σ_neighbours z_g.

Count shared boundary edges with multiplicity. The second replies on
7776→7732, 7783→7782 and 7772→7775 are respectively 4a₄(a₂−a₀),
4a₅(a₁−a₀), 4a₈(a₁−a₆). All vanish and all three receivers respond at
write 3. For positive coefficients this forces a₀=a₁=a₂=a₆=s.
The recurrence now gives

    r_L = 1+ρ−8s−2a₃,   r_R = 1+ρ−8s+a₃,
    r_G = 1+ρ−7s−a₃       on 7766→7767.

Thus a₃=(r_R−r_L)/3=1/18, s=r_G−r_L−a₃=1/9 and ρ=1.
This independent direction holds out r_BK=(r_L+r_R)/2. The equalities
using exact silence need nonzero gains. Arbitrarily small unknown gains
cannot certify silence at finite precision. The difference replay checks
that every responding face before write 3 has all neighbours in the patch.

**2b · Scope.** These tests constrain the relative coefficients entering
the [action derivative](face_derivative.md) at matched records. The
transformation h→2h, A→4A leaves every electric response and subsequent
material rate unchanged. A stable magnetic calibration can separate
the field factors. Converting them into proper time, proper area or a
deflected bearing requires an independent physical standard on these
same preparations. No such conversion or gravitational response follows.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.optical_weight`
from the repository root.
