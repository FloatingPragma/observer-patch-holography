# Does the receiving wave use the material action unit?

**2a · Two different comparisons give 1/108 per squared electric reading.**
The first uses a further BC visit. The second uses a calibrated electric
phase on AB and the first reply at Q. The field result is a prediction of
the [declared c4 quantization](../../../reciprocal_seam/SPEC.md#declared-construction)
under a supplied phase control. The earlier sharp Q frequencies alone
cannot test that transfer.

[Predictions](q_action.json) · [Replay](q_action.py) · [Checks](test_q_action.py) ·
[Q launch](q_release.md) · [Exchange comparison](../row_15/q_work.md)

## Material and phase references

Use fresh simulated copies of the same Level 202 r3000 trial. Count BC,
then AB and CD together. Close sharply as before. On an AD launch the
AB flip rate fixes g via sin²g = 1/2 on 0 < g < π/2. On material copies,
keep the field parked for one further BC visit. Sort by the observed
second word. Compare terminal hops and the full electric exchange odd
frequency on separate copies.

| Word | BC field change | Hop P | Odd O |
|---|---:|---:|---:|
| AC | 1 → −3 | .49976143 | .47643274 |
| BD | 1 → 5 | .49785613 | .42956777 |

The [two-order generator](../../SPEC.md#the-local-comparison) has detuning
d = 4χ or 12χ. Its off-diagonal element is −g, so ½−O = Pd/g.
Thus χ = g(½−O_AC)/(4P_AC), and the BD hop predicts the held BD odd rate.

Calibrate a phase control exp(−is E_AB) **before** BC on fresh equal
superpositions of AD and BC. Use relative signs ±. AB reads −2,+2.
The rates a,b of AC or BD at closure are proportional to 1±cos(4s)
with the same prefactor. The measured .892944 and .107056 give

    s = ¼ arccos((a−b)/(a+b)) = 1/6,      0 < s < π/4.

Relative i tests the sign through (1+sin(4s))/2 = .809185 at g = π/4.
Adding π/2 to s passes all three material settings.

## A separate action calibration at Q

On field copies use the same sharp handoff and held charges, with the
electric and magnetic **means** of the four closures. Supply regular
quantized fluctuations with common covariance, for example displacements
of one reference. This is a follow-up to the sharp field calculation.
Sharp simultaneous values of conjugate fields are unavailable here.
Prepare the same way for both signs of the control.

Write C for oriented face incidence, A for the diagonal face weights and
Φ for magnetic flux. The field update and equal-stop brackets give

    Φ′ = Φ − h C E,       E′ = E + h Cᵀ A⁻¹ Φ′,       [E,Φᵀ] = iκ Cᵀ.

Insert exp(−is E_AB) just before that first free write. It translates Φ
by −sκ times the AB column of C. AB and Q share just the sending face,
with the same orientation. Thus Q's mean changes by −sB with B = κh/A_send.
On AD the two kicks give −½ and +½. Their difference gives B = 3.
Every closure gives the same slope. Without kicks the AC and BD curls
−4,+4 give w = (Q_AC−Q_BD)/8 = h²/A_send = 1/18. Hence

    χ_field = w/(2B) = h/(2κ) = 1/108,      Z = χ_field/χ = 1.

Independently the 7413→7458 seam across the quiet face has opposite
orientation to Q. A unit circulation on its far neighbour lowers Q by
v = 1/9. A calibrated phase there gives slope +6. The held kick on Q
itself must give −(v+w)/(2χ_field) = −9. All three slopes use fresh
copies at the same first field write. At errors ≤10⁻⁵ per probability
and per signed mean, both inversions give .99935 < Z < 1.00065 by
monotone endpoint evaluation. This design tolerance assumes the stated
branches and stable phase control. It includes the AB angle inference.
The remote check takes its own setting as calibrated.

**Control.** With double κ, the unpulsed means and material comparisons
remain unchanged while the field slopes double. Halving the actual phase
gain only after handoff hides this change from every pulsed mean too.
The experiment needs phase transfer across the two uses of the seam.
The declared equality of coefficients is tested here by simulated
follow-ups, with no independent archive of coherent controls.

## 2b · Which energy is fixed?

For X = (E,Φ), use symmetric products in the [free invariant](rail_work.md)

    H* = χ_field (EᵀE + ΦᵀA⁻¹Φ − h EᵀCᵀA⁻¹Φ).

The brackets give i[H*,X] = (X_next−X_previous)/2 exactly. For instance
the electric component is h CᵀA⁻¹(Φ−h CE/2). This selects the action
normalization for the centred difference. In the [local balance](face_balance.md)
the common covariance cancels on subtracting a quiet reference. The
receiving excess on an unpulsed closure is χ_field times the **squared
mean** Q₁. For the comparison U = χ Q₁² this fixes ZU in action units.

On a mode of phase ω the centred derivative carries sin ω in place of ω.
Using E_phys = Z ℏ U/N for proper duration N still requires identification
of this particular current with physical energy and an independent clock.
No single logarithmic generator, proper ball, or gravity coupling follows.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_action`
from the repository root.
