# Two quiet readings with the neighbouring faces open

At 1553752664 the neighbours can prepare the **entire three-face quadratic contrast at release** by integer exchanges and one free field count. No copy needs an individually supplied stationary gradient. The field propagates through every enrolled seam. Every local electric and magnetic mean square agrees between the two arms at release and one count later. Joint readings still distinguish them. One more count breaks the agreement even on the spoke from 664 to 667.

| Difference per normalized trial | Reading |
|---|---:|
| Quadratic field work, including the outer tours | $219852000/2053059404789$ |
| Additive field energy | $(4.28396,4.28410)\,10^{-5}$ |
| Derivative of that energy for a common gain | $(4.6433,4.6644)\,10^{-6}$ |
| Spoke mean square after two free counts | $-13502073856/55432603929303$ |

The positive derivative is **less than one ninth of the energy**. Two quiet readings do not imply the stationarity needed for the zero pressure theorem. The common gain is a controlled variation of the field price. A mechanical interpretation would require an independent calibration against physical strain, the clock and the support costs.

[Integer replay and exact bounds](read.py) · [Receipt](readings.json) · [Independent finite control](test_support.py) · [Acquisition](rings.py)

## One preparation and two terminal appointments

Begin with the [two-lower inventory and three-face experiment](../NOTE.md) on footprint 79044661257994. Add 1553752000 to short addresses. Restore the [OW-02 neighbours](../../../../row_02/enclosure/transport/transfer/escape/README.md) with their actual joins and areas. The [two extra rings](rings.json) extend that acquisition to 61 faces, with authenticated blocks 1485 and 1486 of release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. The extended aperture is used only for the energy bound.

These are new simulated preparations. Use a common initial field satisfying the charges, a common independent blank and vacancies outside the thirteen selected owners. On each trial choose a pair of words $(a,b)$. Apply the exchanges in $a$ with propagation parked. Advance one registered field count. Reverse the exchanges of $a$ and apply $b$ before releasing. Use the same appointments in both arms. The intervals refer to the registered face step and continuing c3 and c6 programme. The booked preparation and its duration are separate.

The table returned by `make()[-1]` contains 425 choices, each with at most 52 exchanges, indexed by the sorted links of the OW-02 receipt. The positive and negative coefficients define separate arms. Divide absolute weights by the common sum $m=2053059404789/55402704000$. All comparisons below are multiplied by $m$ for convenience. Single-site and single-neighbour stock probabilities at release agree. The means of all field displacements agree, so the common initial field drops out. The replay checks every ticket and sums the field work of both parked blocks.

For each preparation compare conditional mean electric readings at release and after one free count on separate terminal copies, subtracting idle copies. Call the results $e,e'$. Let $C$ contain the eleven active face columns and $H$ the inverse diagonal areas. Every edge outside the sampled contacts has zero displacement at release. Initial pulses use only the fifteen core contacts. Flux $p$ has support on the eleven faces and so does $p'=p-C^Te/3$. Thus
$$
 p=3H^{-1}(C^TC)^{-1} C^T(e'-e)+C^Te/3.
$$
The rank check and all reconstructed values are exact. The experiment uses products of conditional means. Common within-copy covariance cancels for these translations. No simultaneous sharp measurement of conjugate fields is needed.

## Designing the comparison

Write the signed raw second moments in blocks $X,Y,S$ for $ee^T,ep^T,pp^T$. Start with the original electric contrast $X$ extended by zeros. Set $Y=XC/6+Z$. In the original zero-based sorted core link order, put $-3/140$ at rows 7 and 8 of column 7 of $Z$ and the opposite values in column 10. All other entries vanish. This reconciles the two contacts shared by faces 2 and 7. The row sums and the diagonal of $C^TZ$ vanish.

The next flux contrast is $S'=S-(C^TZ+Z^TC)/3$. Give it zero diagonal. Matching the next electric squares requires
$$
 \operatorname{diag}(CHS'HC^T)=\operatorname{diag}((XC-6Z)HC^T).
$$
This fixes one entry per touching face pair. Complete the zero row sums on non-touching pairs by the minimum squared norm solution. These choices use no energy or gravity target. The replay checks that the restriction of **all three blocks** to the inner aperture equals the [earlier contrast](../NOTE.md) before normalization.

The early words of length at most three give 65 independent first and second moment vectors on ten free flux coordinates. Total flux fixes the eleventh. Reversing the early word leaves the electric increment $CHp/3$. Solve for the required flux moments, then use actual stock permutations for the charge switches. Eleven returned face tours, twelve independent open exchanges and ten early excursions span the remaining displacements. Subtracting the switches removes the open-open covariance. Remaining cross terms use the four choices of applying both words, each alone, or neither, with signs $+,-,-,+$. Each combination restores the early stocks before the late word. Only returned tours need first-moment corrections. A final idle coefficient balances the arm masses.

## Pricing the field without closing the chart

Use full face columns and areas in the following formulas, padding the measured moments with zeros. Define
$$
 K=HC^TC,\qquad M=H(C^TY+Y^TC)/6,\qquad
 D=HS-M,\qquad B=HC^TXC.
$$
These matrices are written by similarity from symmetric coordinates with $H^{1/2}$ on each side. The [registered identity](../../../../../SPEC.md#electric-seams) gives spectrum in $[0,9]$. Multiply both electric and inverse-area coefficients by $t$, holding the release records, bracket and elapsed interval fixed. On the [additive clock](../../stress/total/retained/ledger/pump/clock/NOTE.md) the angular factor is $f(k)=\arccos(1-k/18)/\sqrt{1-(1-k/18)^2}$ with continuous value 1 at zero. The gain changes the squared singular values by $t^2$ and the mixed quadratic by $t^2$. Since $\operatorname{tr}X=0$, expansion gives
$$
 36m\,\Delta H(t)=\sum_{j\ge0}
 \frac{t^{2j+1}}{9^j(2j+1){2j\choose j}}
 \left[\operatorname{tr}K^j(D+(1-t)M)
 +\mathbf1_{j>0}\operatorname{tr}K^{j-1}B\right].
$$
At unit gain the zeroth term divided by 36 is $1/252$. Differentiation multiplies the bracket by $2j+1$ and subtracts $\operatorname{tr}K^j M$.

Two complete extra rings determine the first five powers on the active faces. A walk leaving the sampled faces and returning takes at least six steps. For $K=9(1+x)/2$ the degree $i$ Chebyshev coefficient of $K^j$ is $(9/4)^j(2-\mathbf1_{i=0}){2j\choose j+i}$. For degrees above five, bound the sum of omitted coefficients times $\sqrt{11\operatorname{tr}F^2}$ for each $F=D,B,M$ by the trace norm inequality on the eleven active directions. Each norm bound is below 100. Beyond power 25 bound the remaining series by the geometric tail with weights $(2j+1)4^{-j}$. The receipt reports rounded endpoints. The sign and ratio tests use rational bounds. An independent SVD and finite difference on the 61-face compression check the calculation.

For a future strain calibration let $u$ denote logarithmic length and suppose its only effect is the same gain $t(u)$ on every electric and inverse-area term with $t(0)=1$. On that hypothesis a bound $|t'(0)|\le 9$ would already suffice to keep $\Delta H-\partial_u\Delta H$ positive for this field. Use the computed endpoints, which give a margin above $8.5\,10^{-7}$ per trial. Spatially varying coefficients require separate bounds. Neither a physical gain slope nor the source contributions of preparing and holding the comparison have been measured.

The energy sign survives absolute error below $4.28\,10^{-5}$ per normalized trial and the gain sign below $4.64\,10^{-6}$. These tolerances describe the comparison after reconstruction. The acquisition supplies no empirical sampling uncertainty. Matching second moments alone does not transfer the earlier code entropy, the full distributions or stationary stress. The field work omits equipment and does not identify a proper area or a complete gravitational source.

Run in RER with the mounted archive and adjacent Collider, or omit the Collider option for the saved acquisition.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
~~~
