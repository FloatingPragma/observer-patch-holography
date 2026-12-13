# Does reconnecting the tenth holder reverse the price comparison?

**The neutral launch still costs more on the conserved duration comparison.** Its excess falls from .18970 to .04392 radians per sweep. Removing any fraction of the last cut cost and any fraction of its exchange cost from the calculation preserves this order. A comparison at a single delay can give the opposite answer.

The result concerns the entire ten-holder preparation. In the reconnected experiment N and P name the **launches**. The charge on the first nine [can change at the first restored visit](nine_native.md).

[Local records and predictions](nine_balance.json) · [Calculation](nine_balance.py) · [Independent arithmetic and controls](test_nine_balance.py) · [Held preparations](nine_meter.md)

## One measurement on both releases

Use the [same ten holders](../row_13/steady_pair.md#what-the-holders-do) from 1557806147 to 1557806862 on Level 202 radius 7,904. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the path and priorities. These are simulated follow-ups on new preparations. Use the lowest held singlet lines N and P, identical total stocks, zero exterior, parked faces and all electric writes. Match four local continuing counts including waits from just before A. In order A,B,C,D the contacts by left seat are (6,2), (7,1,5), (4,8,0), (3). For the held run replace exchange 8 by a wait, keeping its electric term. In the joined run allow every contact from launch.

Pick a delay independently for each trial. Wait that many complete sweeps. On separate copies stopped just before each of the next four visits ask for each cut square in thirds squared and each active exchange's odd probability, including the electric writes. Sum the squares divided by 108 and the odd probabilities times π/2. Equivalently use the [single binary test](../row_13/protected_split.md#what-the-holders-compare) with full scale 32 and count all misses. No price reading acts during travel.

| Delay in sweeps | 0 | 2 | 4 | 7 |
|---|---:|---:|---:|---:|
| Probability, in 131 parts | 29 | 23 | 50 | 29 |
| Joined N minus P at this delay | +.11859 | +.20117 | −.02444 | −.03767 |

Use the same draw rule for both preparations, in either apparatus. It is a calibration chosen from the source calculation after inspecting the results. The latest local reading is at count 31. The weighted difference is **+.043904** on the joined trials and **+.189704** with the hold.

An independent phase comparison tests more than these two means. On fresh copies use (N ± iP)/√2. Fix the relative origin by maximizing the final holder's L rate at count three on the ordinary equal sum, as in the [end clock](nine_meter.md#one-terminal-reading). Apply the same delays. With the hold, the difference between the two signs vanishes. With the restored contact, **plus i costs .022478 more than minus i**. An unread copy of the N/P label erases this difference. All settings include every launch. An error of .0001 per binary frequency after averaging costs at most .0064 on a difference with this full scale. This is a target precision with supplied clocks, settings and preparations.

## Which price the delays recover

Write U for one sweep and D for its four actual visit costs pulled back to sweep start. Use the [stationary calibration](../row_13/steady_floor.md#what-the-observers-measure)

    F = Σ Pⱼ D Pⱼ

with Pⱼ the distinct sweep phase projectors. This is the conserved comparison agreeing with the measured price on every stationary input. It is also the infinite mean of D over successive sweeps. Both descriptions use the **same gate coefficients** in the two apparatuses. Using the [short-arc beat](nine_meter.md#one-terminal-reading) instead would give a negative N minus P difference with the hold.

| Stationary duration mean per sweep | N | P | N minus P |
|---|---:|---:|---:|
| Held, full | 3.153180 | 2.963475 | +.189704 |
| Joined, full | 6.461708 | 6.417788 | +.043920 |
| Joined, last electric cut only | .074152 | .079692 | −.005540 |
| Joined, exchange 8 only | .504640 | .512483 | −.007844 |

The last two rows apply the same stationary averaging to just those terms. Subtracting either contribution with any coefficient from zero to one only **increases** the gap. With the hold the corresponding contributions to the gap are −1/3 and zero. These accounting controls change no gates. The joined full gap exceeds .0425 including the numerical allowances below. The two individual terminal components have strictly negative differences even with those allowances.

The short test recovers **relative** prices. Its joined means on N and P are 3.933710 and 3.889806. It misses the common part by about 2.528 and need not recover the last two rows separately. Any constant added per stock to the total cancels. No rule here prices a U versus an L removed from the guide. Nor is a change of stationary price the work of making the connection. The experiment supplies neither an absolute rest energy for a nine nor a conversion to MeV.

## Why seven sweeps suffice, and six do not

Let V have the two prepared columns. A fresh observation after t complete sweeps gives the two-dimensional array

    Mₜ = V† (U†)ᵗ D Uᵗ V,       M = V† F V.

For the held inputs every Mₜ already equals M. The preparations are stationary and the charge of the first nine separates them. On the joined guide define bₜ from the difference H = Mₜ−M by

    bₜ = ((H₁₁−H₂₂)/2, Re H₁₂, Im H₁₂).

The first two launch costs give the diagonals. The ordinary equal sum gives the real part after subtracting their average. Minus i minus plus i, divided by two, gives the imaginary part. The length of bₜ is the norm of the traceless part of H. A classical mixture of delays matches **every difference** between means on coherent inputs and mixtures in this launch span exactly when its average b is zero.

* For t from 0 through 6 the dot product with (−.34,.224,1) is below −.0037. No mixture of these delays suffices.
* The four points at 0,2,4,7 contain the origin in their convex hull. Form the matrix with columns (1,bₜ). In each row of the inverse, divide the first entry by the norm of the last three. These are the signed distances from the origin to the opposite faces, all above .0018. Even perturbations of length .0008 preserve containment since the maximum projection in every unit direction decreases by at most .0008. The same perturbation changes the earlier separating dot products by less than .00087.
* The simple weights in the table leave average length below .00003 before allowances. Consequently the error on **any two means subtracted** is less than 2(.00003+.0008) = .00166. On the joined phase test the stationary difference is .022424, consistent with the short comparison.

This minimum concerns the **largest delay from launch**, nonnegative classical weights, the unmodified D readout and exact relative agreement for all inputs in this pair. It excludes neither shorter sign tests nor other instruments. The full stationary quantity is conserved. The short readout is calibrated at launch and need not work starting from an arbitrary later copy outside the two-column space.

## Numerical and measurement scope

The receipt lists the pre-visit means at delays 0 through 7 in billionths. The entries for held, stationary, cut and swap are predicted binary probabilities in billionths, so multiply by 32 to recover the means. Columns are N, P, ordinary sum, plus i, minus i. The stationary column calculations use all 6,300 joined lines. No full-spectrum analyser is needed for the short observations.

Use the [residual assumptions](../row_13/steady_floor.md#counting-the-lines-and-numerical-scope) for the finite source calculation. For each normalized trial line i use its unit phase, its residual plus 1.1 × 10⁻¹⁰, and the ratio rᵢ of that allowance to its nearest trial chord. The smallest chord is above 1.6 × 10⁻⁷ and every ratio is below .005. The disjoint disks exhaust the spectrum. Up to phase, the column error is below 1.422 rᵢ. Allow 10⁻¹⁰ on an overlap row calculation. Write aᵢ for the row of overlaps with the computed pair, eᵢ = 1.422 rᵢ + 10⁻¹⁰, and fᵢ for the trial line cost. The sum of visit norms is below 21, so the line price error is bounded by 65 rᵢ + 10⁻⁸ including numerical evaluation.

Subtract a constant c before summing, adding cI back by completeness. For full, cut and exchange take c = 7, 0, 1 respectively. Each compressed price has error bounded by

    Σ [(65 rᵢ + 10⁻⁸)(‖aᵢ‖ + eᵢ)² + |fᵢ−c| eᵢ(2‖aᵢ‖ + eᵢ)] < .0006.

The first term pays for the line cost, the second for the change of the outer product. The [held column](nine_meter.md#numerical-scope) errors below 3 × 10⁻⁷ cost less than .00002 in operator norm on the pair. The common phase convention rotates all b vectors together. Even aligning to the true count-three origin changes the angle by less than .00009 since the reference overlap exceeds .00729 and its error is below 6.1 × 10⁻⁷. The off-diagonal magnitudes are below .1 on the reported arrays. Allow .0007 on each stationary array and .0001 on each direct delayed array, including this rotation, receipt rounding and up to 10⁻⁶ further numerical error. These are conditional computation bounds. A laboratory comparison would require additional sampling and apparatus budgets.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_balance"
~~~
