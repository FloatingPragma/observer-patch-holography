# Which separated neutral reports attain the fourth price minimum?

**With both vacancies between the two charged groups, the holders have 36 independent determinant reports at the minimum.** Sixteen are the [central split](escape.md). Four have the vacancies farther apart and sixteen require an even superposition of two patterns. Requiring just one vacancy inside and one outside gives **24 further directions**.

Changing to the first matching before any more motion raises the mean price by at least **π/4** in phase units. This lower bound is sharp in each family. The [central sixteen alone](herald.md) have the stronger lower bound π/2.

[Calculation](floor_space.py) · [Full list of the twenty additions](floor_space.json) · [Independent integer checks](test_floor_space.py)

## The reports and their scope

Use the [signed ten on the same twelve holders](escape.md#one-launch-and-one-release), from 1557806156 to 1557806862. Keep both end contacts active, the exterior fixed and faces parked. Compare matched continuing records from release, including waits. At a full sweep the fourth matching uses link 5 between holders 1557804864 and 1557804352. This is a calculation of the possible reports and calibration inputs. It supplies no occurrence probabilities on the free launch.

Use C for a colour (+1 in thirds), L for a lower (−3), U for an upper (0) and `_` for a vacancy. Resolve occupancy as well as charge. Require two neutral charged groups in path order, each with three C and one L. Count vacancies strictly between the two charged blocks. U can lie there too. On the three colours of each group require the alternating sign, keeping their names coherent. Write D for the product of the two normalized determinants. The [other colour channels](octet.md) are outside this comparison.

The instantaneous price on matching four is

    H₄ = Σ F²/108 + g(I−S₅),        g = π/4.

F is the signed prefix charge in thirds. S₅ exchanges sites 5 and 6 including the electric write. Reaching 1/9 requires the electric sum of squares to equal 12 and S₅ to be even, since these terms separately have minima 12/108 and zero. To ask for the joint subspace, keep all its alternatives coherent. For example, test the admitted electric patterns grouped in even-swap orbits, then the sign on each orbit with no record of its member. Resolving which member occurred first would spoil the even test. The complete success projector can also be used with just one yes/no bit.

## Counting the alternatives

After the kth charged arrival F is congruent to k modulo four. The least possible squares are 1,4,1,0,1,4,1,0. Equality requires two blocks of CLCC or CCLC, with U and vacancies placed only at zero prefix. Let r,m,s be the numbers of neutral seats before, between and after the blocks. They sum to four. There are 15 triples of counts, four choices of charged blocks and six choices of vacancy seats. Thus 360 of 83,160 charge words attain electric sum 12.

For a given m there are 5−m choices of r,s. Placing both vacancies between the groups gives m(m−1)/2 choices per layout. Placing exactly one there gives m(4−m). Summing gives 60 and 120 words respectively. Forty of the first 60 have adjacent vacancies, with 12, 16 and 12 words beginning the gap at site 4, 5 and 6 respectively.

The fourth price further requires **r and s each at most one** for any supported word.

* If r = 2, link 5 exchanges the last C of the left block with a neutral seat, taking the word off the electric minimum. The swapped word has a unique preimage, so cancellation cannot restore the minimum.
* If r = 3, the contact is the last two members of the left block. A swap of LC takes CCLC off the minimum. A swap of CC in CLCC is odd within D. The reflected argument applies to s. Larger counts leave no vacancy inside.
* In all remaining cases sites 5 and 6 are neutral. Identical entries give one fixed word. Different entries give one allowed even sum of the two words related by S₅.

| Vacancies inside | (r,s) | Fixed words | Even pairs | Dimension |
|---|---|---:|---:|---:|
| Two | (0,0) | 8 | 8 | 16 |
| Two | (0,1) or (1,0) | 8 | 8 | 16 |
| Two | (1,1) | 4 | 0 | 4 |
| One | (0,1) or (1,0) | 8 | 8 | 16 |
| One | (1,1) | 0 | 8 | 8 |

For instance when both vacancies are inside and r = s = 0, the four middle seats have six possible arrangements. Both vacancies or both uppers on 5 and 6 give two fixed words per choice of charged blocks. The four remaining arrangements form two even pairs. With m = 3 the three possible arrangements of the minority neutral seat make one fixed word and one pair.

Of the 20 fixed two-vacancy words, 16 have both vacancies on 5,6. The other four put them on 4,7 with two uppers between them. The sixteen even pairs link gaps (4,5) to (4,6) or (6,7) to (5,7). Thus a detector demanding adjacent vacancies throughout its support and this fourth price accepts only the original 16. A detector for the larger space must retain the nonadjacent alternatives.

**Receiver convention.** `extra(w, cuts)` returns a real matrix with one row per native word and 20 orthonormal columns. Tensor every column with the same D from `escape.projection()[1]`. A fixed word gets coefficient 1 and the two words in an even pair each get 1/√2. Order columns by the smaller native word, using vacancy < C < U < L. The receipt lists the words for each column. Adding the original sixteen central directions spans the full two-vacancy minimum. Every member of this subspace acquires only the common phase exp(−i/9) on a fourth visit.

## A price comparison with a sharp control

Prepare any admitted fourth-minimum input. On fresh copies compare the same cut readings and the three exchange signs priced by the next matching 8,4,0, before evolving the input. Each negative sign contributes 2g to the mean multiplied by its probability. The change is

    Δ = g ⟨3I−S₈−S₄−S₀⟩.

Every surviving word starts with either a neutral seat next to C, CL or CC. The swap raises the electric sum above 12 in the first two cases. In the last case the determinant gives a minus sign. The mean of S₀ is therefore at most zero, even on coherent superpositions of the two vacancy classes. The other two swap means are at most one. This proves Δ ≥ g.

To attain equality take CLCC on 0…3. On 4…6 use the uniform positive sum over the three arrangements of two vacancies and one U. On 7…10 take CCLC and CLCC with equal positive amplitudes. Put U at 11. Use D on each term. The six words together are even under S₄, S₅ and S₈, while S₀ has mean zero. Exchanging the roles of U and vacancy on the neutral seats gives the one-interior-vacancy example. Both predict a negative-sign rate of one half at 0 and zero at 4 and 8.

As a control reverse the relative sign of the two right blocks. The electric readings and fourth minimum are unchanged, but S₈ now gives a negative sign with certainty and Δ becomes 3g. These are instantaneous comparisons. A conserved separation cost, persistent constituent identities and the occurrence of the extra directions after a free release are distinct questions.

## Independent check and replay

The test enumerates all charge layouts and expands the two determinants into 36 signed ordinary colour words for each of the 180 electric-minimum patterns. For their unnormalized columns Y the integer matrix M = Yᵀ S₅ Y satisfies M³ = 36² M. Since YᵀY = 36I, the full even intersection has projector (M²+36M)/(2·36²) in normalized coordinates. Equality in the whole-swap upper bound forces the full vector to be even. The test matches this projector entry by entry and checks the next matching by literal permutations.

Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit `--mounted` to use the deposited chart.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.floor_space" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_floor_space"
~~~
