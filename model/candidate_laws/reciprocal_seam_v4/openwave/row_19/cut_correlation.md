# Can shared information predict the sign of an extra source?

**Two frequencies from one pair predict a positive, zero or negative change of recurring action, at exactly the same amount of shared information.** A single phase at another home switches the result. The mean displacement comparison is unchanged. Interpreting the action as a field gain still leaves a choice that affects the inferred curvature.

[Readings](cut_correlation.json) · [Calculation](cut_correlation.py) · [Tests](test_cut_correlation.py) · [Pair detector](../row_28/pair_chart.py) · [Duration calibration](../row_26/member_duration.md)

## 2a · Local records kept fixed at launch

Use [Level 202 group 4077605815](../row_26/member_duration.md), radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the placement and order. The following are simulated v4 releases. Supply the matched starts, coherent preparation and exterior fixed within each field setting. Visit 02,45 then 01,24,35 and repeat. Count all continuing records including waits. Receiver 02 comprises homes 1359201938 and 1359201950. Home 3 is 1359203431. The numbers 0…5 here are group indices.

Mix incoming fields f=0 and −1 equally. Keep the choice hidden during each trial. In neutral vacancy order 0,2,3 prepare the conditional mixtures

    H(z) = [ 0    0   −z ] / √2,     ρ₀=(I+H)/3,     ρ₋=(I−H)/3.
           [ 0    0    z ]
           [−z*   z*   0 ]

Here |z|≤1. H has eigenvalues 0, ±|z|. One implementation chooses its eigenvectors with the indicated probabilities and withholds the pilot label. At z=0 the placements and fields are independently shuffled. In every arm the average placement is I/3. Even given f, the chance of a vacancy at any one neutral home is 1/3. The whole initial 02 marginal is unchanged because the only varying entries connect to slot 3. The first-sweep duration response also stays fixed.

Changing the argument of z only applies a local phase on the vacancy at 3. Thus every reduced spectrum at launch, including any with the field flag, is unchanged by this rotation. In particular, at |z|=1 the field and neutral placement share log 3 minus the entropy of (2/3,1/3,0), or **2 log 2 / 3 nats**. For each such arm the two conditional matrices commute, so comparing f with the common eigenbasis outcomes on calibration copies attains this value. The flag and collective basis are extra calibration access. Individual vacancy counts alone give no such information.

Use the [two relative placements](../row_26/action_frame.md), Q with columns (1,−1,0)/√2 and (1,1,−2)/√6. Then Q†H Q has diagonal zero and upper entry √(2/3)z. The summed reading K=Σ Q†ρ_f Q/2 is I/3 throughout. Thus m=tr K=2/3 and all three Pauli components vanish. Any survey using only this summed cut gives the same comparisons.

## Which part of the correlation does the action see?

Let a_f,b_f be the independently calibrated recurring duration excesses for sharp launches at 0,2, measured against intact in the same field. The [time reversal identity](../row_26/action_frame.md#independent-sharp-readings-and-error) gives the corresponding two-mode operator P_f upper entry √3(a_f−b_f)(1+i)/2. The conserved reading belongs to the full propagating sector. P_f gives its expectation on these launches. Write z=x+iy. Against shuffled the shift in radians per matched record is

    Δ = tr[(P₀−P₋) Q†H Q]/6
      = (a₀−b₀−a₋+b₋)(x+y)/(3√2)
      = .00031172828 (x+y).

This is a covariance. The intact reference cancels on subtraction. The same formula applies to each of the five [individual responses](../row_26/member_regions.md). Their shifts in visit order for the first row below are +.0042033, +.0018653, −.0021539, −.0016739 and −.0017999. Treating this contrast as an everywhere positive addition at those five contacts would already fail.

At 02 use a fresh trial for each stop. Immediately before the next 02 turn record one if both stocks are neutral and the exchange sign is odd, zero otherwise. Retain every trial. No field tag or intermediate measurement enters. Calibrate changes from shuffled at z=1 and i, then reserve the four comparisons below. With u=(1+i)/√2:

| z | Click at 4 | Click at 6 | Recurring excess | Shift from shuffled |
|---|---:|---:|---:|---:|
| u | .01443317 | .14617336 | .22672211 | +.00044085 |
| −u | .01541214 | .14388151 | .22584041 | −.00044085 |
| u* | .01515871 | .14583715 | .22628126 | 0 |
| Shuffled | .01492266 | .14502744 | .22628126 | 0 |

The 02 pre-turn detector is blind at launch and write 2. Through the first two visits slot 3 cannot reach 02. At write 4 the pilot coefficients are (−.00017920,−.00051303). They differ, so one reading cannot fix x+y on the disk. With write 6 the two by two determinant exceeds 6.6 × 10⁻⁷. This proves minimality through six for this detector and family. For write n let dₙ be the click rate minus shuffled. With exact pilot and price calibration,

    Δ ≈ −.53530505 d₄ + .15605431 d₆
      ≈  .03026625 d₁₈ − .01186987 d₂₀.

The later pair was selected for better conditioning. At absolute error ε per difference the two price errors are below .692ε and .043ε respectively using full coefficients. A finite test of the predicted shift on separate copies uses the [random delays](../row_26/member_duration.md#1--which-part-of-the-action-recurs) of up to 8,188 unprobed sweeps, then squared electric and active odd readings. The calculated shift agrees within 4 × 10⁻⁹ in all four arms. These are ideal expectation comparisons. Sampling and calibration errors are additional. The zero at u* follows exactly for every conserved contact while later local clicks distinguish it from shuffled.

## 2b · Would the extra reading change curvature?

The summed cut alone cannot assign the gain above. Even when one includes the covariance, its continuation across preparations matters. At z=u/2 choose the common point K★=I/3. For nearby K add Q(K−K★)Q†−tr(K−K★)ss† to each conditional preparation with s the uniform unit vector. Both matrices have a positive margin at the origin. Compare two continuations, one keeping z fixed and one scaling it by m/m★. They agree at the reference, have identical summed cuts throughout and are physically admissible on a neighbourhood.

Let P be the average of P₀ and P₋, and δ the shift at u/2. In the [conditional scalar prescription](../row_28/affine_patch.md#2b--the-implications-of-using-this-gain), on the same open chart and with the same gain and length units L, the two affine gains predict

| Continued gain | Sectional curvature times L² |
|---|---:|
| tr(PK) + δ | det P = .04678881 |
| tr(PK) + δ m/m★ | det(P + δI/m★) = .04701337 |

For an affine gain only its derivatives enter this curvature. A constant shift changes the interval normalization but leaves that curvature unchanged. Vary just m by +.04. The two protocols now predict **.14619265 versus .14662289** on the same write-18 test. Absolute errors below .000215 on the measured rate separate these exact alternatives. The test distinguishes the preparation rules. It cannot select a physical continuation from one launch.

The geometry held fixed here consists of the registered contacts, matched timing convention and the proposed summed-cut comparisons. No proper metric has been determined. The covariance is supplied at preparation. OW-19 would require the law to select an excess, its amount and spatial profile, with a checked implication to observed gravity from motion and light. The experiment separates a signed action contribution from an information count and leaves those physical premises open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -m "$m.cut_correlation"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_cut_correlation"
~~~
