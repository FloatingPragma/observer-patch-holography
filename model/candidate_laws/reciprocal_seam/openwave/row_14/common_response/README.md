# What part of a push depends on two groups together?

**[Does a pulse that reaches the nine make them recoil?](../release_standard/README.md)** One contact at 10–36 can read all 52 moving field components. Two phase readings at counts three and five predict an exchange work change of +0.020437 at count four. The two groups give a response ratio of 11 to 6. Matching the charges in the detector removes the difference. The pulse leaves the nine holders unchanged, so this comparison gives no recoil mass.

**The neutral nine always have the larger joint variation in the work left after this round trip.** This holds on all 20,128 directed paths of ten contacts. The ordinary mean gives the opposite ordering on 581 of them at full duty. A single yes-or-no detector also tests the joint response. Seven opening probabilities predict an eighth of **.779448**. Independent contributions would give **.895287**.

[Calculation](study.py) · [Receipt](result.json) · [Direct clock propagation and controls](test_study.py) · [Translation experiment](../rest_response/README.md)

## What changes on one observer's clock?

This exploratory calculation uses the complete Level 1 enrolments in `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the contacts. The preparations, moves and detectors are commissioned follow-ups. The examples were chosen after inspection.

Keep the [810 sharp charge assignments](../separated_clock/README.md#one-reference-for-the-whole-transition), their weights at full or half preparation duty and the corresponding neutral and converted positive classes N and P. Place them in order on the first ten of eleven holders. Leave one gap. Start each word at the stationary gradient with common transverse vacuum and zero magnetic centre. The fixed outside companion reads upper for N and lower for P. Use 78 for the original path. The calculation allows any holder off the route.

Book whole exchanges into the vacancy, first from slot 9 to 10, then 8 to 9 through 0 to 1. Return in reverse order. Count **one** subsequent record at every participating holder between successive exchanges, including at the turn, under c3 and c6. All single or vacant services are quiet. At the end check that each stock including upper labels has returned. On copies of each sharp assignment compare the mean c5 work above the original stationary reading after removing the controls. The excess is carried by the moving field modes. Occupation readings give the same comparison by the [work spectrum](../../row_13/radiation_exchange/PROOF.md). The stationary part and companion are unchanged. A fixed additive cost per stock or charge cancels exactly.

The three triples are identified by occupied rank. The holders compare occupancy and signed outward sums in thirds. Each triple has two colours and one weak slot. For one fixed gap and minority triple, the three weak slots vary independently and uniformly. There are 27 words. Obtain the work **mean for each word** before comparing them. The variability here is among these means. The fluctuations of individual detector counts are a separate matter.

## Remove every explanation involving just one triple

Allow any baseline and any sum of three terms, one arbitrary function of each triple's weak slot. Fit them separately at every gap, minority, path and charge class. For each word subtract this best least-squares prediction. Record the mean square left over, then average over the opening probabilities and take the square root. This gives the residual RMS in the original units. Any additive one-triple change to the mean work disappears.

| Route at full duty | Mean N | Mean P | Residual RMS N | Residual RMS P |
| --- | ---: | ---: | ---: | ---: |
| 7,6,9,11,10,36,39,38,77,57,54 | .695664 | .519709 | .109429 | .060841 |
| 49,69,71,68,34,35,32,70,29,31,30 | .368832 | .476807 | .097194 | .039966 |

The original route recovers the signed neutral profile on return. On the second route the distance from the middle occupied rank to every slot agrees with the path ruler even at the turn. Of the 4,530 routes with this stronger property, 166 reverse the mean at full duty. At half duty 325 reverse it overall, 115 among those 4,530. None reverses the residual ordering.

## Why the pair response has a fixed ratio

Let q be the ten signed slot readings, with gap zero. The excess work is qᵀKq/18 for one common symmetric response K. The following argument applies to **any** such quadratic with a shared K. At an occupied triple g the three charges have the form 1 − λ_g e_j, with j the weak slot. The charge difference λ is 4 for a lower, 1 for an upper. Let D be the three-by-three block of K between two different triples g,k after subtracting row and column means and adding back the block mean.

The contribution left from those two triples is λ_g λ_k D[j_g,j_k]/9. Every other term in that block depends on at most one slot. The three centred pair terms are mutually orthogonal by independent uniform slots and their zero conditional means. They are also orthogonal to every allowed one-triple function, so their sum is exactly the least-squares residual.

* For pairs meeting the minority, both classes give product 4.
* For the two majority triples, both weak labels are lower on N and upper on P. Their products are 16 and 1.

Thus the difference of residual mean squares, N minus P, is **255 ‖D‖² / 729** for the majority block, using the sum of all nine squared entries. This conclusion requires the measured charge contrasts and the matched preparation. It cannot establish those charge assignments by itself.

## Does the common detector resolve that block?

Let C denote enrolled face boundaries, A the declared areas and Y = I − C A⁻¹ Cᵀ/18. On a seam write bᵢ for the unit vector in forward orientation. The two signed impulses for slot i are −qᵢ bᵢ at count 9−i and +qᵢ bᵢ at 10+i. The [registered step](../../../SPEC.md#electric-seams) preserves the quadratic. Its positive modes rotate with cosine given by Y, so the inner product of two electric pulses n counts apart uses the Chebyshev polynomial Tₙ(Y). The static component has cosine one and cancels between opposite impulses. Expanding all four products yields

    Kᵢⱼ = 2 bᵢᵀ [T_|i−j|(Y) − T_(i+j+1)(Y)] bⱼ.

For every path and every one of 30 gap and minority combinations, take the largest absolute rectangular difference in the majority block. This compares four words, switching each majority slot between two choices with the minority fixed. The smallest maximum over the 603,840 cases is at least .0002318 in K. The calculation uses exact integer recurrences and rounds each T entry to the nearest 10⁻⁷. A K entry costs at most two grid units and a rectangle eight. For the mean comparison round the difference of second moments divided by 18 on the same grid. Their entries are bounded by 1/2 and those of K by 4. The 100 products therefore cost under 310 grid units in total. All mean signs clear this error.

The rectangle is unchanged by centring. Its size is at most twice ‖D‖. Even P therefore has residual RMS above .0000042 in every case, excluding a single work line after any one-triple corrections. A 10⁻⁶ absolute error per conditional mean still resolves the selected P rectangle of at least .0002318/9. These are required resolutions, without a claim that all rare words are easily sampled.

**Control.** Use the earlier [independent random waits](../rest_response/README.md#a-finite-clock-calibration) between every pulse. Their mean rotation is zero in every moving mode. Every cross term vanishes after averaging over timing. The surviving mean is a sum of individual squared charges times calibrated coefficients. Both residuals vanish. The test also propagates electric and face records directly at unit spacing and fits the one-triple functions by a separate linear solve.

## One binary check on the original route

Use gap 9, minority triple 1 and minority weak slot 0, numbering from zero. Switch the first triple's weak slot between 0 and 1 and the third's between 0 and 2. Take all four combinations in both classes. The binary detector asks whether all moving modes are empty on return. For a coherent electric displacement the [no-count probability](../../row_04/quantum_flight/PROOF.md) is exp(−Σ|α|²). Amplitudes are linear in the impulses. Hence negative log probability obeys the same pair theorem with its own common quadratic. With subscripts for the two switches,

    N₁₁ = N₀₁ N₁₀ / N₀₀ × (P₁₁ P₀₀ / (P₀₁ P₁₀))¹⁶.

The seven-input prediction agrees with the separately propagated eighth probability within 10⁻¹⁰ numerically. Deleting the pair response sets the factor to one. For 16 million independent sharp copies per setting, Hoeffding's bound and a union bound give probability below .006 of any absolute frequency error above .0005. All eight probabilities exceed .77. The total log error in the identity is then at most 68 × .0005 / .7695, below .045 against the .13856 log contrast. This is a sensitivity calculation. No such sample was drawn.

## What would weigh the nine?

The line exclusion applies to this imposed transport and the measured field work. A different response involving two triples can change it. Independent mixtures of the same sharp words also pass, so this experiment alone cannot certify coherent binding. The moves prescribe displacement and supply work. The [mass comparison](../../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1948) still needs calibrated momentum and energy of the same freely recoiling body or an independently identified empty-region reference. **OW-14 remains Partial locally.**

Run from the research repository root. Add `--archive` to the study command to check the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.common_response
python -B -m "$m.study"
python -B -m unittest "$m.test_study"
~~~
