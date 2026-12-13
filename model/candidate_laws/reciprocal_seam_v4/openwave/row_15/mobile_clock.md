# Can one observer compare all four mobile preparations?

**Holder 1557806145 can read four relative frequencies from one yes/no question.** Three predict the fourth. Their differences predict a second experiment measuring the central charge with the companion isolated throughout. This separates a clock signal from the cost of running the interactions. Even allowing independent energy zeros and whole turns, no common multiplier with magnitude at most 2,600 converts the four mobile and held internal cost gaps into the measured frequencies within the stated errors.

[Local rates](mobile_clock.json) · [Native evolution](mobile_clock.py) · [Checks](test_mobile_clock.py) · [Mobile preparation](../row_14/mobile_charge.md) · [Held comparison](nine_internal.md) · [Companion prices](companion_gap.md)

## One final contact

Use the same [eleven holders](mobile_clock.json) from 1557806145 to 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contacts and priorities. The launches are simulated follow-ups. The preparation and phase settings were chosen with the earlier charge and duration readings known.

The left holder keeps U on N or L on P. The other ten seats contain the mobile nine and a vacancy. Use the two lowest stationary duration lines in each prepared symmetric sector, indexed 0,1. Each of the four launches has the same overall inventory, zero exterior flux and all electric writes. Keep faces parked and the left exchange off but its field on. Count four continuing records per sweep including waits on every holder. Begin just before visit A. In eleven-seat numbering the exchanges are (7,3), (8,2,6), (5,9,1), (4).

For any pair (i,j) launch an equal coherent sum of Nᵢ and Pⱼ with a controllable phase on P. At the first A after n sweeps permit the left exchange as well. Priority 45 places it in this first visit, disjoint from 7 and 3. At count 4n+1 the left holder reports L or other. This last operation can change the charge of the mobile group. No earlier record distinguishes N from P. Calibrate zero phase separately for each pair by maximizing the yes rate at n = 0. Keep that setting for all later delays.

On fresh copies measure the four yes rates a,b,c,d for relative factors 1,−1,i,−i from that origin. Every trial contributes. For sweep multipliers exp(−iq) and the same terminal effect at every delay, linearity gives

    Zᵢⱼ(n) = (a−b + i(d−c))/2 = Zᵢⱼ(0) exp(in bᵢⱼ)
    bᵢⱼ = q_Nᵢ − q_Pⱼ  modulo 2π.

The average of a and b equals the average of the two individual launch rates. Leaving the final exchange off makes every rate 1/2. Copying the N/P label **before** opening and leaving the copy unread keeps the average but removes the interference. These controls distinguish a transfer probability from a clock reading.

| N line | P line | Absolute contrast | Angle from n = 0 and 1 in radians per sweep |
|---|---|---:|---:|
| 0 | 0 | .010009 | −.016465 |
| 0 | 1 | .002018 | −.528195 |
| 1 | 0 | .036369 | −.249749 |
| 1 | 1 | .027303 | −.761479 |

The first two delays predict subsequent contrasts at n = 4 and 9 to within 10⁻⁸ in numerical replay. The three stronger comparisons give b₀₁ = b₀₀ + b₁₁ − b₁₀. With only the zero-delay contrast of the weak pair, this predicts its complex contrast at count 37 to within 10⁻⁸ as well. Those are arithmetic checks. At an absolute rate error of .000003 including preparation and phase settings, each complex contrast has error at most √2 times that. For a strong comparison the angle error is at most 2 asin(√2 × .000003/.010), below .00085. Multiplication by nine and summation of the three errors cost at most .023 radians on the weak forecast, plus the zero-delay and final rate errors. The supplied trials assume repeatable coherent preparation and the [spectral calibration](../row_14/mobile_charge.md#verification-of-the-finite-comparison).

## Check with the mobile charge reader

A fixed preparation of the other sector cancels from b₁₀−b₀₀ and b₁₀−b₁₁. These measure q₁−q₀ within N and P respectively. A separate check uses the [central charge means](../row_14/mobile_charge.json) at counts 0 and 4. The leftmost holder never opens this time. Within each charge use the two individual lines and their normalized sums at relative factors 1 and i. For readings a,b,c,d, form

    C = c − (a+b)/2 − i[d−(a+b)/2].

Then −arg(C(4)/C(0)) gives the same angle. Both comparisons agree within .0000005 radians in replay. At .000003 e error per charge mean the error in C is at most 2√2 times that. Since its magnitude exceeds .0038 e, allow .0045 radians for this independent angle. The multiplier test uses the stronger left-holder readings.

## Can these be one measure of energy?

On independent copies add the pre-visit squared cut readings divided by 108 and active odd frequencies times π/2 over four visits. Use the difference of these costs between the two stationary lines of **one charge**. The fixed parked cost drops out. The [held nine](nine_internal.json) supplies two more internal clocks with a separate local readout. A separate offset in each of the four comparisons cancels, even if the energy of a parked charge is unknown.

| Preparation | Cost gap d | Angle q₁−q₀ on the short arc |
|---|---:|---:|
| Mobile N | .062105 | −.233284 |
| Mobile P | .080949 | +.511730 |
| Held N | .357200 | −.227230 |
| Held P | 1.023589 | +.902537 |

Test q₁−q₀ + 2πk = λd with independent integers k and a single real λ. Allow .0002 on each mobile gap, .0001 on each held gap and .003 on every angle. The [integer interval check](test_mobile_clock.py) adds another .000001 on each for display rounding. For each admissible turn, divide the interval for the lifted angle by the positive cost interval. Intersect the unions for successive rows. The test encloses a turn between 6.283185307 and 6.283185308 and enumerates every integer that can reach the chosen gain range. It tests the measured gaps directly, without a prior choice of positive or negative frequency.

* The two mobile comparisons exclude every |λ| ≤ 700. At 704.9 the turns 7 and 9 can fit within the cost errors.
* All four exclude every |λ| ≤ 2,600. At 2,726.2 the turns 27, 35, 155 and 444 can fit the four gap intervals. These examples test the scope of the exclusion. They do not derive a clock scale.

The probe establishes relative phases for prepared systems and rejects one linear conversion of their duration responses. It leaves other response laws, frequencies outside the tested gain range, the rest frame and an independent scale in seconds open. No mass or particle identity is assigned.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.mobile_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mobile_clock" "$p.test_nine_internal"
~~~
