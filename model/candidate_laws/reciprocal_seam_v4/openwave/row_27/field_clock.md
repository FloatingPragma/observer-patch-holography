# Can electric records time the pulse at B?

**2a · Two electric changes and the two face curls fix the field step in face units, given zero initial magnetic flux and full retention.**
On two active preparations B and K infer identical steps. They predict
the third electric change and a later material sign. Two further launches
give opposite third changes despite identical final signs.

[Exact records](field_clock.json) · [Calculation](field_clock.py) ·
[Independent normalized replay and scale control](test_field_clock.py)

Use the [balanced launches](../row_26/balanced_signal.md) at (t,u) =
(0,0) and (2,0), with B assigned positive colour 2 as in the
[two-clock comparison](wake_clock.md). The settings select supplied
initial circulations. The Level 202 r3000 chart, shot 0, seed 2026120202,
comes from release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated post-seal releases. A completed quiet primary
service on an upper and vacancy would give zero transfer. The separate
one-positive ABCK pilot on this chart uses different stocks and visits.

Release GA, CD, EH for two unobserved visits apiece, park charges for
three free field writes, then repeat the source visits to return the
stocks. Each of the six transfers has zero summed incident field cost.
Preparation and readout are extra. Count continuing field writes from
the end of the outward visits. On matched copies B (1597177784) and
K (1597177787) read E along BK. The boundary observers sum their
oriented electric readings around its two faces, X on the BK side
and Y on the KB side. The receipt lists the six darts per face.
Use the same signed units and zeros on all links within a launch.
No source visit touches BK.

## Hold out the third change

For integrated magnetic flux b, field step h and face weights A, write
the [free update](../row_29/released_wave.py) locally as

    b' = ρ b − h (X,Y),    E' = E + h (b'L/A_L − b'R/A_R).

Start with zero b. Put D₀ = 0 and Dᵢ = Eᵢ − Eᵢ₋₁. Eliminating b gives

    Dₖ₊₁ = ρ Dₖ − a Xₖ + c Yₖ,    a = h²/A_L,    c = h²/A_R.

Use the registered retention ρ = 1. In both trials D₂ = D₁ and
X₁ = Y₁ ≠ 0, forcing a = c. At t = 0 the first curls (−18,−9)
give D₁ = 1. At t = 2 they are (−20,7) with D₁ = 3. Thus **both
coefficients are 1/9** independently. A common electric gain cancels.

| t | E₀,E₁,E₂ | 81(X₂,Y₂) | Predicted and read D₃ | Held odd rate |
|---|---|---|---:|---:|
| 0 | −2,−1,0 | 220,−509 | 0 | .49705271 |
| 2 | −4,−1,2 | 770,−1417 | 0 | .50884135 |

The return leaves BK unchanged. Predict its one-visit odd sign,
including the electric exchange, with the separate
[D and L calibration](../row_26/contact_transfer.md) on the short
branch. For d = χ(½−E₃), ω² = g²+d², the rate is
½−dg(sin ω/ω)². This uses E in thirds and common g,χ per material
visit. It agrees to 10⁻¹² on fresh copies counting every outcome.
Transfer the first electric calibration without refitting to t = 0,
u = −2 and +2. Summing (Yₖ−Xₖ)/9 over k = 0,1,2 predicts D₃ = −2
and +2 respectively. Both yield E₃ = 0 and the same material rate.

As a sensitivity check, treat ρ as an unknown constant. The three rows
(−Xₖ,Yₖ,Dₖ) have determinants 527/9 and 391. Using all three dates
therefore identifies ρ = 1. At ρ = .95 the first two dates still fit
positive coefficients, but the measured curls would predict D₃ =
527/14220 and 23/180. This tests a local equation on the same data.

## 2b · Which step do the observers share?

At ρ = 1 allow absolute error ε ≤ .01 per electric reading about these
records. Each curl error is at most 6ε. The first two rows have inverse
infinity norm below .34, so each coefficient error is at most
.34(4+12/9)ε/(1−.34·12ε) < 2ε. Since |X₂|+|Y₂| ≤ 27, the held
equation residual is below 60ε for positive ε. With fixed face weight,
ε = 10⁻⁶ bounds the inferred step ratio √(a₀/a₂) within 19 parts per
million of one. This is a design allowance, with no measured shot error.

One independent integrated magnetic reading gives h = −b₁L/X₀.
The two raw values 6 and 20/3 recover the registered 1/3 in calibrated
units. Their inferred step ratio is one even with an unknown common
magnetic-to-electric gain. Without stable calibration, replacing h by
λh, all A by λ²A and b by λb preserves the entire electric history.
A magnetic gain divided by λ also hides that change. This is a units
ambiguity, tested on the full patch.

The [material beat](wake_clock.md) differs by about 139 parts per
million **after** the return. The comparison above constrains field
steps **during** propagation. Equating the two requires a stable
relation of the two appointments to proper time and a fixed spatial
and propagation standard. Neither follows from matching the visit order.
No gravitational lapse or physical area has been measured here.
