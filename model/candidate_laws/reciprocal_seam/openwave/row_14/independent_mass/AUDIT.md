# Independent review of recoil, group retention and the signed profile

**Pass on the specified monitored guide. Hold the free mass inference.** The same fixed detector distinguishes a coherent three-group preparation from its dephased control after the kick. The neutral group profile keeps a positive central reading and negative outer readings. The two ideal gain curves cannot share a positive relativistic shell at equal physical impulses. The discrepancy is much smaller than the precision established for any physical probe here.

Reviewed 12 December 2026 on release `20261203-electric-seams-v1`, Level 202 radius 7904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [receipt](receipt.json) checked here has SHA-256 `d98d120ac44d30a36a8e3ee36360d84acfde0f87ce9693253b3dda3201aa2eab`. The [replay](read.py) and all five tests passed. The numerical cross-check below uses the specified contact costs and guide as inputs. It reconstructs the electric terms and recoil independently of the transfer polynomial.

## Which detector readings survive?

Station 1557806850 compares the return current with the 1557806862 leg, using the neutral hand at 1557806863–1557806861 on calibration copies. The active lower link changes from b−3 to b, so the signed left-minus-right price in units of duty is ((b−3)²−b²)/18 = 1/2−b/3. An upper exchanges with a vacancy at constant charge. The dimer reading alone leaves the identity of free weak products open. The balancing point b=3/2 is an imposed background.

For each measured gap, the [independent-fragment test](../return_threshold/PROOF.md#independent-fragments) bounds the weighted score by seven under the fixed counts. Across any proper independent split, at least one of the eight exchanges changes a count fixed on one side. For each remaining unordered exchange, twice the weighted contrast is at most the sum of the two weighted probabilities with weights squared. The same positive weights (8,1,8) apply to every gap and every component of a mixture. Summing numerators and denominators separately therefore preserves the ceiling. Recording the minority deletes the two corresponding exchanges and leaves six. That control keeps the charge readings. The centred profile uses the fifth occupied rank before opening the charge record. It does not require choosing the most positive site.

The [all-wait argument](PROOF.md#retaining-every-frequency-after-the-kick) bounds the distance of the kick to one isolated line. Unitary propagation keeps this distance constant up to phase. Each shell has at most two terms with weight at most two in ninths, so the square-root norm perturbation used in the proof is at most twice the amplitude error. This covers every waiting time while the monitor and width restriction remain imposed. I checked the signs and score separately by propagating all 27 amplitudes at exposures 0, 1, 32, 1,000 and 100,000 for both duties, both classes and all four nonnegative settings. The smallest observed score exceeded 7.60481 and the smallest neutral signed shell margin exceeded 0.00017486 e on this finite check. The receipt's conservative bounds are lower.

## Independent spectral comparison

Distribute the dial phase equally over the nine shape hops by a diagonal change of basis. In this convention the kick leaves the original shape vector unchanged. The overlap with the moving lowest line directly tests the trial distance. For a prefix of t members of a triple with site mean μ in thirds, the charge variance is t(3−t)(1−μ)². This follows because the one exceptional member is in the prefix with probability t/3. Other completed triples have fixed totals. This variance plus the squared mean current supplies every diagonal electric price, including the repeated seam at a vacancy.

At 83 decimal digits all 16 direct Hermitian minima lay within the reported brackets of width 10⁻⁶⁵. The overlaps agreed with the printed line probabilities and all kick distances were smaller than their bounds. On the third dial the neutral and positive line scores were respectively 7.999413 and 7.604819 at full duty and 7.777619 and 7.999385 at half duty. These line checks complement the separate unfiltered comparisons above.

| Duty | First gain N | First gain P | Fractional ratio rise, second over first | Third over first |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1.571318 × 10⁻¹⁴ | 1.719948 × 10⁻¹⁴ | 2.454428 × 10⁻¹⁵ | 6.436991 × 10⁻¹⁵ |
| 1/2 | 1.616282 × 10⁻¹⁴ | 1.694225 × 10⁻¹⁴ | 1.292634 × 10⁻¹⁵ | 3.390066 × 10⁻¹⁵ |

The ratio is P gain divided by N gain. At equal squared momentum s times a common squared signal speed, a positive shell gives this ratio as (√(M_N²+s)+M_N)/(√(M_P²+s)+M_P). Here M_N > M_P would be necessary. The logarithmic derivative of the ratio with respect to s is then negative. Since both gains increase, s must increase. Both signs in the table contradict that prediction. This test even allows each dial its own common momentum calibration. The [exact brackets](transfer.py) carry the decisive sign. The power series at zero independently limits the inference from leading curvature alone.

The following optional check uses mpmath from this directory. It reads the receipt only for comparison and imports no experiment code.

~~~python
import json
from mpmath import mp

mp.dps = 83
with open("receipt.json") as f:
    report = json.load(f)
for h, result in enumerate(report["results"]):
    gains = []
    for p, name in enumerate(("N", "P")):
        b = -mp.mpf(3)*p/2
        base = mp.matrix(27)
        for gap in range(9):
            for k in range(3):
                i = gap*3+k
                base[i,i] = 17*(1+int(bool(gap)))
                flux = b
                for j in range(1,9):
                    group, r = divmod(j-1,3)
                    z = 2 if (group == k) != bool(p) else -1
                    mu = mp.mpf(z)/3
                    flux += mu
                    var = (r+1)*(2-r)*(1-mu)**2
                    base[i,i] += (1+int(j == gap))*(flux**2-b*b+var)/(18*(1+h))
                    if j == gap:
                        continue
                    if j%3:
                        base[i,i] += 1
                    elif k in (group,group+1):
                        base[i,i] += mp.mpf(1)/2
                        base[i,gap*3+2*group+1-k] -= mp.mpf(1)/18
                    else:
                        base[i,i] += mp.mpf(4)/9
        levels = []
        for n in range(4):
            w = mp.exp(-2j*n*mp.atan(mp.mpf("0.1"))/9)
            H = base.copy()
            for a in range(27):
                c = (a+3)%27
                H[a,c], H[c,a] = -w/2, -w.conjugate()/2
            E,V = mp.eighe(H)
            lo,hi = result[name]["energies_x1e65"][n]
            assert lo < E[0]*10**65 < hi
            levels.append(E[0])
            if n == 0:
                rest = V[:,0]
            overlap = abs(mp.fdot(rest,V[:,0],conjugate=True))
            data = result[name]["readings"][n]
            assert abs(overlap**2-data["line_success"]) < 5e-9
            cap = data["all_wait_without_line_filter"]["distance_upper_x1e8"]
            assert mp.sqrt(abs(2-2*overlap))*10**8 < cap
        gains.append([x-levels[0] for x in levels[1:]])
    ratios = [y/x for x,y in zip(*gains)]
    print([mp.nstr(r/ratios[0]-1,13) for r in ratios])
~~~

## Scope and grade

[OW-14](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L116) remains **Partial locally, expected 🚧**. The same-guide kinetic comparison shows a larger leading neutral inertia. Returning the positive guide to balance requires a half-integer current sector. Under registered integer writes, a stationary neutral line that can reach that sector has the opposite central sign on the stated compact comparison. Thus the stopped chamber release, balanced motion and signed profile cannot simply be combined to infer free masses.

The exterior work, shared physical impulse and ruler, independent body identities, and evolution after removal of the guide remain open. The [OW-13 release](../../row_13/contrast_floor/AUDIT.md) concerns different supports and detectors. Its field separation result cannot establish custody on the moving guide. Neither the tiny gain discrepancy nor the repeated joint signal excludes another physical preparation.
