# What a single contact reveals about two moving charges

**Holders 1678 and 1679 see the same transfer probability with the companion lower on either side. The odd exchange probabilities differ by .094134.** The two readings on each side recover the price gradient of each ordered position. Together they predict a later sharp report after the two lowers have met. The electric price per link agrees with the [longer interference comparison](interleaved.md) without routing any remote alternative.

[Calculation](rank_price.py) · [Records](rank_price.json) · [Checks](test_rank_price.py) · [Contact control](../rest_reference/contact_phase.md) · [OW-23](../row_23/README.md)

## Two reports on the same contact

Use the [same two-lower preparation](interleaved.md#what-moves-and-what-the-holders-record) on 22 holders, Level 4 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the contacts. These are simulated follow-ups. The other 178 positions and compensating exterior are held, the faces parked. Each enrolled observer counts continuing records including waits. The first matching contains the active pair 7–8 at 1678 and 1679.

Start a lower sharply at 7, the companion at j. Both can move on the first matching. On separate copies at count one measure p, the frequency of a lower at 8, and o, the odd probability of the 7–8 exchange including its electric write. Keep all companion outcomes. Train only on j = 0 and 20 at circulation u = 0. Moving the companion across the receiver also changes the **initial local cut reading** from u−4 to u. The contrast requires no instantaneous signal from the companion.

| Companion j | u | Transfer p | Odd o | Inferred rightward price Δ per count |
|---|---:|---:|---:|---:|
| 0 or 5 | 0 | .499046 | .547067 | −.148148 |
| 12, 18 or 20 | 0 | .499046 | .452933 | +.148148 |
| 0 or 5 | 17 | .448546 | .182719 | 1.111111 |
| 12, 18 or 20 | 17 | .419534 | .124105 | 1.407407 |

Either placement leaves the other active pairs disjoint. The two positions cannot reverse order during this count. Up to an additive constant the active local generator is g(I−S) + Δ P₈. Its mean starts at g and ends at 2g o + Δ p. Thus r = Δ/g = (1−2o)/p. The exact two-site rotation gives

    H = √(1 + r²/4),     p = sin²(gH)/H²,
    g = asin(H√p)/H,     Δ = rg.

Use 0 < gH < π/2 and resolved transfer. Both training settings give g = .78539816. Write Δ₁ for the first lower in path order and Δ₂ for the second. The electric square gives Δ₁ = 8χ(u+2), Δ₂ = 8χ(u−2). Their difference gives **χ = (Δ₁−Δ₂)/32 = 1/108**. A common additive site shift cancels in the difference. The separate average changes by 8χu under circulation. Applying the two measured parameters to the remaining placements and the larger circulation predicts the table within 10⁻¹². A retained copy of the hop just before the sign measurement preserves p but sends both odd frequencies to 1/2. This control would erase the inferred contrast.

## An exact limit on what the measurement distinguishes

For any number of identical lowers among colours on an ordered path, write x₁ < … < xₖ for the lower positions. Let nⱼ count lowers at or before cut j, so the forward reading is Eⱼ = Bⱼ − 4nⱼ for fixed Bⱼ. For any fixed cut prices χⱼ, telescoping each square in nⱼ gives

    Σⱼ χⱼ Eⱼ² = Σⱼ χⱼ Bⱼ² + Σᵣ Vᵣ(xᵣ),
    Vᵣ(x) = Σ over j ≥ x of χⱼ [16(2r−1) − 8Bⱼ].

The first term is common. At cut x the rightward price of rank r is 8χₓ(Bₓ−4r+2). Comparing successive ranks measures 32χₓ. Thus an electric square and these ordered position prices with the same exchange give identical generators **even at encounters**. No receiver on this domain can distinguish the two formulas. A sum of identical one-body site prices would instead give zero rank difference. The contact rule remains a separate obligation.

## A sharp prediction after the encounter

At u = 0 start at 5 and 7 on a fresh copy. Check only the final presence of a lower at 1678. Use the measured uniform gradients in Δ₁ x₁ + Δ₂ x₂ at every count. The first matching can put both lowers at 6 and 7 and the next activates their common bond. On such a contact the whole exchange fixes the word, so g(I−S) contributes zero. A calculation simply charging g for each occupied endpoint would add 2g there. That alternative agrees on every one-lower trial and on the two-lower calibration. A separate control retains the registered exchange and drops only the electric gradients.

| Stop | Predicted and directly observed | Charging 2g at occupied contact | Zero gradients |
|---:|---:|---:|---:|
| 1 | .500954 | .500954 | .500000 |
| 5 | .500002 | .500002 | .500000 |
| 7 | .567886 | .508402 | .562500 |
| 20 | .192496 | .107025 | .250000 |

The checks compare the ordered calculation with the native 231-word release and independently evaluate the occupied-contact alternative. The later records are held out of the local calibration. Stops and controls were explored on the known model.

At 10⁻⁵ absolute error on each training probability the interval calculation gives |δg| < .000014 and each |δΔ| < .0000371. Subtract a common scalar to centre each position at 10.5. The electric error then has norm at most 21 times the gradient error. The exchange derivative has norm at most four because a disjoint matching has at most two active transfers in each word. Telescoping the twenty unitaries bounds the final probability error by 20(21 × .0000371 + 4 × .000014) < .017. The count-20 contrasts exceed twice this budget. These bounds assume the registered schedule, linear gradients, branch and calibrated sign comparison. No counting precision is claimed.

The sign detector measures a rank difference at one cut. The same price works when the companion starts two or thirteen links away on opposite sides, and within each ordering across the tested distances. This resolves a source of apparent variation in the moving response. It leaves open a coupling that changes with probe scale and an onset tied to an independently identified lightest charged excitation.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.rank_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_rank_price" "$p.test_interleaved"
~~~
