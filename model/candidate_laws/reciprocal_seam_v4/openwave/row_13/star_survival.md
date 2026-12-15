# What does a repeatable separation of the four signals cost?

**On the original Level 1 star the number that matters is close to 89.4%.** Ask whether the lower lies apart from the connected colour triple at release and on separate copies five counts later. Require the alternating colour sign too. At 89.3% on both tests an apparatus can recover value at every price stop. At 89.5% on both it must deliver value by count two. A requirement of 99.9% at both stops is impossible even with unrestricted preparation.

[Calculation and independent replay](test_star_survival.py) · [Original quartet](../../research/registered_persistence/SIZE.md) · [First free split](../row_04/star_gap.md) · [Nine-member comparison](paid_survival.md)

## 2a · The first five visits

On the Level 1 star let 0 hold the lower, with 16, 3 and 4 sharing the alternating three colours. Holders 12, 1, 7 and 8 begin vacant. Keep zero exterior and every electric write. These simulated follow-ups reuse release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Use the [deposited order](../row_04/star_gap.json) A (12–16 and 4–7), B (0–4), C (0–16 and 4–8), D (0–3), E (1–3). Each holder counts every continuing record including waits.

Just before A allow one supplied preparation preserving inventory and conserving the total active price with the apparatus. Use the same repeatable launch on every trial. At either count 0 or count 5, before switching back to A, ask for an isolated lower, a connected positive triple and its alternating sign. Read the occupancy and charge layout, keeping the six colour orders coherent for the [sign comparison](../../research/registered_persistence/SIZE.md#what-the-small-detector-sees). Call this combined event G. Keep every attempt. No intermediate mark is left on the five-count trials.

On other copies read the combined pulse and switch supply loss just before each of the five visits. Count the switch due there. Units are radians per continuing record. Each active price is the sum of electric squares divided by 108 plus π/2 times the sum of active odd rates. Each visit preserves its active price. Thus the expected debit at each stop is the active mean minus the original incoming h = 3/108 + π/2 = 1.598574. The largest free mean over these stops equals h. The unaltered free launch gives zero split probability at release and .054636 after five visits.

| Required true probability on each endpoint test | Peak expected debit over the five stops |
|---|---|
| 89.3% | A supplied preparation gives a negative debit throughout |
| 89.5% | Above .003 already before C |
| 94% | Above .25 already before C |
| 94.1% | No preparation in this experiment |

The positive bounds also apply to mixed launches and retained references. The controls use a known pure input. The peak concerns the stated stops. Reset, eventual repayment and late escape are separate questions.

## 1 · The finite bound

There are 280 charge layouts and one alternating direction per layout. Each of the 1,680 ordered words has a unique electric record. The check projects the electric diagonal and all seven swaps to these 280 directions and verifies closure. Exactly 18 layouts pass G in this block. Let V collect their unit columns, G = VV†, U the full sweep, Q = U†GU, and C the third active price pulled back through A and B. On the orthogonal block both success projectors vanish and C is positive semidefinite.

For ideal free evolution the sum of endpoint probabilities is at most 1 + σ, where σ is the largest singular value of V†UV. Indeed the matrix with columns V and U†V has Gram matrix with identity diagonal blocks and those overlaps off diagonal. Its squared norm is 1 + σ. For the top singular pair r,l with V†UVr = σl the normalized sum of Vr and U†Vl gives equal probabilities (1+σ)/2. Starting before A this gives .940937 to six places. For starts A through E respectively the values of σ² within .000001 are .777701, .599022, .599008, .681184 and .777662. The price claims use only A.

For a = 2.499999 and b = 2.617241 the small matrices give

    C − aG − bQ ≥ −2.9774 I,
    C − 7(G + Q) ≥ (1.858 − 7 × 1.88) I.

The weights were found by exploring the matrices. Only these inequalities enter the lower bounds. A trial using the lowest vector of the first left side gives endpoint rates .893706 and .893706 and active means 1.543015, 1.057043, 1.596018, .511084 and 1.187075. The equal-probability singular pair gives peak 1.886074. If only the first test is required, minimize the sum of all five pulled-back prices on V. This gives a certain initial split with peak 1.273099 and later probability .146005.

## Resolution and scope

Use the [paid pulse and fresh switch apparatus](paid_breakup.md#2a--pay-the-pulse-and-the-switches) unchanged. Every price is below 8 since each link magnitude is at most 3 and at most two contacts are active. The guarded switch packets change the last probability by at most .000025 and each price by less than 10⁻⁸. The preparation error for the two supplied pulses is below .000035 in vector norm. A projector probability changes by at most the vector error for normalized vectors. Thus the high trial still exceeds .94. For lower bounds subtract .000025 from the last probability only, then allow .00012 on each of the two prices compared and 10⁻⁸ switch bias. For prepared upper bounds allow also 8 × .000035 on a price. The stipulated probability thresholds must hold after measurement uncertainty.

Cholesky checks have residual row sums below 10⁻¹⁰. Assume operator errors below 10⁻⁸ on the overlap Gram matrices and .00005 on each weighted price difference. The independent control replay uses all 1,680 words and the native link turns. Allow 10⁻⁶ on its reported means and probabilities before apparatus errors. These bounds neither require the fragments to stay apart between tests nor imply independent neutral bodies. The [scoped persistence proof](../row_04/SCOPE.md) concerns a different, single-marker preparation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_star_survival"
~~~
