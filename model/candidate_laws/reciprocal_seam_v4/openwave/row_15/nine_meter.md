# Can one holder compare the neutral and positive nines?

**The last holder reads a relative phase of −.012761 radians per four counts.** At the same settings, four visits cost the neutral preparation **.189704 more** than the positive one. Restoring the last contact makes the beat visible and also changes the charge being tested. These are measurements on two complete preparations. Assigning either difference to the rest masses of the first nine holders would require a further argument.

[Terminal records](nine_meter.json) · [Calculation](nine_meter.py) · [Checks](test_nine_meter.py) · [Independent propagation on 113,400 words](nine_native.md)

## The two preparations

Use the [signed ten](../row_13/steady_pair.md) on the Level 202 radius 7,904 path 1557806147 to 1557806862. The contacts and priorities come from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a controlled follow-up. Label holders 0 to 9 along this path. The numbers here refer to seats on the apparatus.

Keep both exterior readings zero, all nine electric terms and all their writes, with faces parked. Replace just exchange 8 by a wait. Count four continuing records on each holder from the agreed launch, repeating A (6,2), B (7,1,5), C (4,0), D (3). The registration supplies the [local turns](../../SPEC.md#the-local-comparison). The hold, timing, coherent line preparations and phase control are apparatus choices.

The ten contain six positive C, two neutral U and two negative L. The same stock totals make any common price per stock cancel. At seat 9 hold U for N or L for P. The first nine then necessarily have charge zero or +1 in units of e. Read it from the end fluxes. This separation is imposed. Each of 252 layouts has five colour singlet directions. Select one preparation per sector by minimizing the stationary duration reading F across all 1,260 directions together, allowing coherent superpositions.

On separate copies stopped before each visit, sum the squared cut readings in thirds divided by 108 and π/2 times each active odd frequency. The four means add to F on any repeating line. For other inputs F is the infinite sweep average, or the mean of calibrated line prices on the same input. It is conserved on this calendar. Let q denote the observed phase convention with sweep multiplier exp(−iq).

| Preparation | Least F | Next F | q at least F | Least F with symmetric colours |
|---|---:|---:|---:|---:|
| N | 3.153180 | 3.510380 | 2.152652 | 1.027988 |
| P | 2.963475 | 3.987064 | 2.165413 | 1.163751 |

The last column repeats the minimization on the fully symmetric tensor with two of each colour. This reverses the duration ordering at the same stock counts. Subtracting that reference separately gives 2.125192 and 1.799724 per sweep. This comparison needs a choice of reference for each preparation. No transition between colour sectors is assumed.

## One terminal reading

Prepare the equal coherent sum of the two lowest lines, multiplying P by a controllable phase. Wait n complete sweeps with contact 8 held. Take A, B, then the original C including 8. Holder 1557806862 reports one bit at count 4n+3, whether it now holds L. No earlier branch record may distinguish the launches. Fix the relative phase origin by maximizing that rate at zero delay. Record rates a,b,c,d at phase factors 1,−1,i,−i relative to that origin.

For the common terminal effect E on the two inputs, the off-diagonal term gains the factor exp[i n(q_N−q_P)]. Therefore

    Z(n) = (a−b + i(d−c))/2 = Z(0) exp[i n(q_N−q_P)].

The phase of Z(1)/Z(0) calibrates the prediction. The absolute rate has a constant part (a+b)/2 = .268435 and contrast |Z| = .007290. All launches enter the denominators. Copying the preparation label into an unread register removes the contrast. Leaving 8 closed cannot mix the two labels and likewise gives no beat.

| Sweeps n | a | b | c | d |
|---:|---:|---:|---:|---:|
| 0 | .275726 | .261145 | .268435 | .268435 |
| 1 | .275725 | .261146 | .268528 | .268342 |
| 8 | .275688 | .261183 | .269178 | .267693 |
| 32 | .275126 | .261745 | .271330 | .265541 |
| 64 | .273427 | .263444 | .273749 | .263122 |

The two-delay forecast matches the further directly propagated contrasts within 10⁻⁷ in numerical replay. Using F_N−F_P instead fails already at one sweep by more than .0014 in complex contrast. With absolute rate error 10⁻⁶ the angular calibration error is bounded by 2 asin(√2 × 10⁻⁶/.00729) < .00039 radians per sweep. A forecast n sweeps away incurs up to n times this angular error in addition to the calibration and readout errors. These are target resolutions on repeat trials.

## Change the exterior

Supply a through flux of −1 in thirds. The left incoming and right outgoing readings are both −1, with the compensating return outside the tested path. Add −1 to every internal cut, leaving every divergence unchanged. Keep this boundary fixed throughout each new run. The price includes only the nine internal terms and the active exchanges. Exterior work to prepare this control is unspecified.

* Reselecting the lowest F lines gives 3.735510 and 2.859894. The local phase difference becomes **+.620345**. The same two-delay rule again predicts the three later readings.
* Keeping the original amplitudes and shifting the matching electric records at preparation gives |Z| = .00848 at zero and .05540 at eight. Resetting the relative phase origin cannot remove this change. These launches no longer give the single-frequency clock.

Even at zero exterior, subtracting the last cut from P alone removes 4 × 9/108 = 1/3 per sweep from its F and q. That convention reverses the short-arc phase ordering while retaining the .202465 discrepancy between the two differences. It changes the accounting. The actual clock includes this contact. Neither a whole-turn choice nor a stock total fixes the price of a nine separated from its environment.

## What stays together?

At **every** offset the N mean charge at the centre is +.00856, each immediate neighbour is below −.119 and the outermost two seats read +.19050 each. These are signed mean charges in units of e on independent trials. The profile has a positive outer rim. The P centre reads +.15211. Three even signs on the current positive rank pairs occur together above .791 on both preparations. The [five-setting comparison](../row_13/collective.md) exceeds .237. The fixed first-three versus last-three determinant test gives at most .01522 and .01056 respectively, below the 1/9 guaranteed for **any classical mixture** of the ten determinant assignments.

There is also a cost bound with all eight internal exchanges left active. At each layout allow a different choice of two alternating triples of positive ranks. Allow arbitrary coherent amplitudes across layouts and arbitrary mixtures of the resulting inputs. At a given layout permit only one partition per pure input. Write v₀ for the least line at the chosen offset, f₀ and f₁ for lower bounds on the first two prices. The squared projection of v₀ onto any such assignment space is at most

    b = sum over layouts of max over partitions |⟨determinant pair, v₀(layout)⟩|².

By Cauchy, every unit input there has weight at most b on the least line. Hence F ≥ b f₀ + (1−b) f₁. Taking the worst offset and numerical allowances gives **F > 3.284 on N and > 3.363 on P**. The held least lines therefore cannot evolve into these assignments. Coherent sums of different partitions at a fixed layout span all five colour directions and escape this test.

[Disconnecting the fragments](../row_13/nine_split.md) gives higher minima still, with a different meter. [Releasing the companion](../row_13/nine_release.md) changes the first nine's charge on .42500 and .49793 of attempts at its first visit. Conversely, projecting the original ten's lowest and second-lowest lines onto the held N and P lines succeeds on .03229 and .08853 respectively. These are probabilities for supplied terminal tests. They do not establish natural production, lasting species or a dissociation energy.

## Numerical scope

The [sweep residual argument](../row_13/steady_floor.md#counting-the-lines-and-numerical-scope) applies separately in each sector. The Hermitian projection Re U + .271 Im U gives trial columns only. With 1.1 × 10⁻¹⁰ added to each unit-circle residual, every ratio r of residual to nearest trial chord is below .005. The resulting disjoint spectral disks exhaust the space. Column displacement is at most √2 r/.995 up to phase. Even with the shifted cuts the sum of visit norms is bounded by 4(√172+3)²/108 + 8π/2 < 23. Allow 70r + 10⁻⁸ per price. The least columns have r below 2 × 10⁻⁷. All other prices clear the listed second price less .001. Allow .0001 on the least price and .00001 on b, with .00002 on reported binary effects including reconstruction. These conditional numerical bounds concern the true repeating lines. No approximate column is iterated for an infinite time claim. Receipt integers use billionths.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_meter" "$p.test_nine_native"
~~~
