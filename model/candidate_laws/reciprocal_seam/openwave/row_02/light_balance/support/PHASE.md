# A stationary field difference from arrival counts

**The same five local comparisons work on all five apertures once observers measure the circulation as well.** With a fourth face across 688–691, the five contacts alone give 97/702. The first magnetic readings add 7/1404. Their sum, **67/468**, agrees with the separate stationary comparison. The blank is missing one negative and three positive stocks. What it costs to supply the material remains undetermined.

[Design and prior information](DESIGN.md) · [Direct reference](README.md) · [Rates and magnetic readings](phases.json) · [Decoder](phase.py) · [Independent propagation](test_phase.py) · [Finite proof](Projection.lean)

## One counted wait per observer

Use Level 202 footprint 79044661257994 on the [same five sets of complete loops](README.md), release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive identifies enrolled contacts, original charges and partner. The detector settings and probabilities below are calculated on fresh copies. The stationary mean field and ground fluctuations are supplied separately on each aperture.

1. For each row of the [exchange table](README.md#read-one-exchange-per-copy), park the field during the earlier exchanges. They leave the last contact's electric reading unchanged. Its last exchange adds one third of e in the indicated direction.
2. Give that exchange two opportunities, one counted field step apart, with [balanced pulses](../../dressed_charge/ECHO.md#a-charge-reading-that-cancels-a-static-bias). Use phase 0 and −π/2 on the early alternative on separate launches. Each endpoint reports whether the exchange occurred. Keep both arrival and nonarrival. An irreversible record of the order gives ½ at either setting.
3. On sharp copies, apply the full last exchange either before or after the step. Compare magnetic readings on all loops at the end of that step. Keep the preceding exchanges identical. The [Collider kernel](meter.mjs) checks both orders and repeats them with the original double and its partner vacant.
4. Decode with face boundaries, arrival probabilities and magnetic differences alone. The direct check compares the squared readings of two separately prepared stationary fields. Those prices were known when the test was designed.

## Why the observers can recover the difference

With the [specified clock, action and covariance](../../../../SPEC.md#declared-construction), let T shift the last seam by +1 and U advance the field once. The early history applies UT, the late history TU. Their overlap is the expectation of U†T†UT. The magnetic factor commutes with T and cancels. Translating the electric factor gives

    C = ⟨exp[−i(2E + 1)/108]⟩
    X = (1 + Re C)/2          Y = (1 + Im C)/2.

E is the outward reading in thirds before the last exchange. The preceding shifts displace the fields but leave the covariance unchanged. With a Gaussian preparation the visibility is exp[−Var(E)/(2 × 54²)]. For face matrix M, each unit eigenvector u of MᵀM at λ contributes 9(Mu)ₛ²/Ω to the variance on seam s, with Ω = √(λ − λ²/36). [Covariance derivation](../../dressed_charge/PATH_CLOCK.md#full-field-calculation). The phase therefore reads the mean here. Asymmetric mixtures need their own calibration.

The five shifts act on distinct seams. Write w for their vector sum and F for the original mean. Three times the phase of the product of the five measured overlaps equals (‖F‖² − ‖F+w‖²)/36 on the small-angle branch. No single history removes four stocks. On sharp copies, summing early minus late magnetic readings and multiplying by −3 gives c = Mᵀw. Staging drops out. The columns of M span all circulations on each tested aperture.

    R = M (MᵀM)⁻¹ c
    stationary blank = F + w − R
    corrected release = 3 arg(∏ C) + cᵀ(MᵀM)⁻¹c / 36.

Removal of the four signed readings fixes the new outward sums. Subtracting R leaves them unchanged and cancels all circulation. The stationary blank is a gradient, perpendicular to R. The first estimate falls short by exactly ‖R‖²/36. Lean checks this implication in `stationary_from_probes`. A separate numerical check advances each early and late oscillator state through 18 levels per mode, including the staging fields.

| Apparatus | From the phases | Signed loop readings c | Correction | Direct stationary excess |
|---|---:|---|---:|---:|
| Original three loops | 5/36 | 0, 0, 0 | 0 | 5/36 |
| Add the loop across 688–691 | 97/702 | 0, 0, 0, −1 | 7/1404 | 67/468 |
| Each of the other three additions | 5/36 | 0, 0, 0, 0 | 0 | 5/36 |

**Resolution and controls.** The minimum visibility exceeds 0.99869. With absolute error ε on each probability the phase error per link is at most arcsin(2√2 ε/0.99869). At ε = 0.000008 the combined error for two five-link costs is less than 1/1404, their smallest nonzero difference. Magnetic mean errors strictly below 1/60 give the exact integer c by rounding. These prospective bounds assume exact settings and the stated phase branch. No sampling precision is claimed. Rotating a single detector reference by 0.01 radian moves the recovered work by 0.03. Recording the delivery time makes the phase unreadable.

## Can a charged single be priced this way?

The original double gives identical field readings. Even a hypothetical total for a neutral group would permit adding k to the negative member and subtracting k/3 from each positive supplier, with the same total for every number of copies. [Lean identity](Projection.lean) · [Conserved material offset](../../coherent_reference/README.md). The experiment isolates the electric part of this [supplier comparison](../../catalogue_balance/SUPPLIER.md). It gives no value for the material term, including zero. A [separate test](DISCHARGE.md) asks whether the group can give this energy back as light.

From the research root, run the mounted replay in [README](README.md), then

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support
python3 -B -m "$m.phase" --verify
python3 -B -m pytest -q -W error --pyargs "$m.test_phase"
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/light_balance/support/Projection.lean
~~~
