# Measuring the radiation on the opening contact alone

**A and its neighbour recover 1/14 of field energy from three electric readings.** They need no readings around the faces. One extra face defeats this calibration even though the first two checks agree.

[Six readings and controls](readings.json) · [Collider replay](acquire.mjs) · [Decoder](measure.py) · [Tests](test_measure.py) · [Independent field balance](../branches/README.md)

Use the two [ordinary openings](../branches/README.md) on footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each short address. The aperture comes from the archive. Both preparations and all readings here are calculated on fresh copies. Start with the same stationary field and c5 fluctuations, a double at A (664), 968 empty and the vacancy at either H (688) or B (667). The other neighbour holds the neutral upper.

## What the two endpoints compare

Use separate copies for each signed mean, oriented out of A in thirds. The receiver reports the opposite sign. Sort by the sharp material outcome. Read immediately after the repair and again after one and two matched records of free propagation under [c2–c6](../../../../../SPEC.md#declared-construction). The two coin values agree. Each transfer has probability ½. When the lower stays at A, the readings stay at −11/7 toward H or −6/7 toward B and give zero radiation.

| Transfer | Opening | One record | Two records | Stationary part | Radiation | Stationary work change |
|---|---:|---:|---:|---:|---:|---:|
| A to H | 10/7 | 16/21 | −10/189 | 4/7 | 1/14 | −1/12 |
| A to B | 15/7 | 31/21 | 125/189 | 9/7 | 1/14 | +1/28 |

To calibrate, compare copies with and without the [local phase pulse](../../../../row_26/catalogue_source/weights/NOTE.md) exp(−iE) on that contact. The pulse shifts the adjacent face fluxes by −κ times the oriented contact row of the face boundary matrix M, with κ = 18. At lags one through three, the differences K₁, K₂, K₃ on either contact are −12, −44/3, −160/27. Set r = K₂/K₁ = 11/9. Require K₁ nonzero, |r| < 2 and K₃ = rK₂ − K₁.

**Why the third check matters.** For each eigenvalue λ of MᵀM, the two free updates give recurrence coefficient u = 2 − h²λ, with h = 1/3. Writing w for the squared projection of the contact row onto that eigenspace, its three kick responses are −κhw times (1, u, u²−1). Thus (K₃−rK₂+K₁)/K₁ is the variance of u with weights proportional to w. Exact zero selects one visible frequency even if several directions have that frequency. Adding the enrolled face across 996–999 keeps K₁ and K₂ unchanged, but K₃ becomes −6. The residual −2/27 rejects the inference at either contact. These are exact means. For a comparison with errors, assume absolute uncertainty at most 1/210 on each kick response. On these intervals |K₂/K₁| < 5/4. The sum of the absolute partial derivatives of K₃−K₂²/K₁+K₁ is then at most 2+2|r|+r² < 7. Thus the residual error is below 1/30, less than half the separation. This distinguishes these two apertures. A finite tolerance cannot exclude arbitrarily weak extra modes.

## From three readings to work

For the three readings p, q, t, the stationary part is b = (p+t−rq)/(2−r). Subtract b to get x, y, z. The [two-bank work identity](../../../../row_26/catalogue_source/weights/NOTE.md#why-the-local-comparison-gives-work) reduces to

    R = [[0, −K₁], [K₁, 0]]
    a = R⁻¹ (x,y)ᵀ
    h W = −a·(y,z)/2 = (xz−y²)/(2K₁).

The transfer is a single electric write on the read contact. Its circulating projection lies along the one direction excited by the calibration in the visible eigenspace. The two consecutive electric readings span that oscillator since K₁ is nonzero. For both transfers (x,y,z) = (6/7,4/21,−118/189), giving h W = 1/42. Divide by the declared step to get 1/14. Since each contact borders two unit faces, K₁ = −2κh also checks h = 1/3 against the supplied kick and action unit. To recover the stationary **work change**, subtract W from the total field change (p²−e²)/36, where e is the no-transfer reading. Only that seam changes at the opening. This last step uses the matched initial fields.

The one-contact result covers the displacement from this single write with unchanged covariance. An extra circulation M(1,1,1)ᵀ has positive work and stays invisible at both contacts. The comparison cannot price the material preparation or identify a rest energy. The direct aperture costs were known before this detector check.

## Replay

From RER with the adjacent Collider and [mounted archive](../../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.ringdown
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -p no:cacheprovider -q --pyargs "$m.test_measure"
~~~

The tests use only deposited receipts.
