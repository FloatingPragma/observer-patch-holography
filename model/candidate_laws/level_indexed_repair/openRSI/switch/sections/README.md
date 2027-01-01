# What do the two sides of one section predict?

**2a and 2b · Four readers on A's receipt clock.** A positive area conversion balances the four single-reader entropies exactly between the two openings. It predicts that C,D together need at least **0.0985795 nats** of room below their initial generalized entropy ceiling. Their section grows and their joint entropy rises. A,B see the same section grow while their entropy falls.

## Seven sections from the books

Use the [four-reader openings][four] with 5,400 extra units at T. At each receipt from P, A marks the entrance. Compare the four preceding last numbered doors. Keep entrances 82–136 and 137–191 separately. All 12 long records pass the separated-trip check. Each tour visits the 55 admissible quadruples once. The Level 2 and bounded Level 202 records give 24 dependent checks, with no fitted sampling weights.

With D at C, read U,B,W,D as A,B,C,D. With D at A read them as C,B,A,D. Use the [terminal matrix and work ruler][ground], including the factor of one half for paths ending at either D outlet. Use just the four readers as vertices. Their work volume satisfies $(6V)^2=6/55$ in both openings.

Write $l,r,t$ for the successive directed edges along U,B,W,D. Their Gram matrix $H$ follows by consecutive differences of both indices of the terminal matrix. In order $l\wedge r,l\wedge t,r\wedge t$ the area Gram matrix is
$$
55 C_{ij,km}=55(H_{ik}H_{jm}-H_{im}H_{jk}),\qquad
55 C=\begin{pmatrix}14&-6&4\\-6&15&-6\\4&-6&14\end{pmatrix}.
$$

For a singleton cut, the three crossing midpoints form a triangle at half the linear scale of the opposite face. It bounds one eighth of the volume. For a pair cut, the four crossing midpoints form a parallelogram with sides half the two within-pair edges. Exchanging the pairs by a vertex permutation preserves volume and exchanges the halves. Thus for section area $A_s$ and the table's wedge coordinates $v$, the count $55v^\top C v$ equals $55\cdot64 A_s^2$ for singletons and $55\cdot16 A_s^2$ for pairs.

Readers can also check each count directly. Let L, M, R denote a last payment in either direction on UB, BW, WD respectively. When all three bonds occur, one reader pays outside. Call its position the exit.

| Side | $v$ | Event at the entrance | Count |
|---|---|---|---:|
| U | 0,0,1 | M and R | 14 |
| D | 1,0,0 | L and M | 14 |
| W | 1,1,0 | L and exactly one of M,R | 17 |
| B | 0,1,1 | R and exactly one of L,M | 17 |
| UB | 0,1,0 | L and R | 15 |
| UW | 1,1,1 | Exactly two bonds, or all three with exit B or W | 27 |
| UD | 1,0,−1 | M and exactly one of L,R, or all three with exit U or D | 20 |

Indeed the three diagonal entries count the respective bond pairs. All three bonds occur six times, with exits U,B,W,D occurring 2,1,1,2 times. For UW the sum of the diagonals counts every two-bond case once and each three-bond case three times. The cross terms subtract 16, leaving the two interior exits. For UD they subtract eight from 28, retaining the four endpoint exits. These equalities are checked on the same census. Extending them to other preparations requires another test.

## Fit on one reader and test the pair

Use Shannon entropy in nats of the named readers' joint numbered doors, keeping D's two exits distinct. For a histogram $n$ put
$$
P(n)=\prod_i n_i^{n_i},\qquad H(n)=\ln55-\ln P(n)/55.
$$
The endpoint histogram is $e=(13,21,21)$ and the interior one is $i=(15,16,24)$, both sorted. Moving D from C to A moves A from endpoint to interior. Its section count rises from 14 to 17. The [auxiliary O,A,B,C section][four] instead falls from 9 to 8. On the four readers,
$$
\eta=\frac{8\sqrt{55}\,[H(e)-H(i)]}{\sqrt{17}-\sqrt{14}}
=0.1164566572\ldots
$$
makes $H+\eta A_s$ the same for all four singleton cuts in both openings. C makes the reverse change and B,D are unchanged. This fits one independent finite difference.

Keep the physical labels AB and CD. The common section changes from UB to the complement of UD. The count goes from 15 to 20. Both sides enclose $V/2$ throughout the comparison.

| Joint doors | D at C | D at A |
|---|---|---|
| AB | 5,5,5,8,8,8,8,8 | 4,6,6,6,6,9,9,9 |
| CD | 5,5,5,8,8,8,8,8 | 3,5,5,5,5,8,8,8,8 |

Write the entropy changes as $-x$ for AB and $+y$ for CD. Direct division of the integer products gives
$$
55x=\ln\frac{3^{78}}{2^{88}5^{15}}>0,\qquad
55y=\ln\frac{2^{24}}{3^3 5^5}>0,\qquad
g=x+y=0.1062862517\ldots .
$$
Conditioning each pair on the other still gives opposite changes, $-y,+x$, since the joint entropy of all four stays $\ln55$. As a control, AD and BC reproduce the reverse comparison. AC and BD keep their histograms and their common section.

## How close can both sides be to saturation?

Allow each side $j$ a separate fixed ceiling $C_j$. A constant area offset on each side can be absorbed into that ceiling. Write $d_{js}=C_j-H_{js}-f_s\ge0$ for the deficit in opening $s=0,1$. The change $c=f_1-f_0$ can include any common area charge or common volume correction. Then
$$
d_{AB,1}+d_{CD,0}=g+d_{AB,0}+d_{CD,1}.
$$
At least one deficit is **$g/2$ or larger**. This is sharp with free $c$. Set $c=(x-y)/2$ and take each ceiling equal to the larger of its two readings. A common ceiling with no relative offset instead gives $d_{AB,1}-d_{CD,1}=g$ and the same choice of $c$ attains maximum deficit $g$. Opening-dependent side offsets can evade the test. Exact saturation then requires the AB charge change to exceed the CD charge change by $g$.

For the positive singleton conversion and fixed work volume,
$$
 c=\eta\frac{\sqrt{20}-\sqrt{15}}{4\sqrt{55}},\qquad
 d_{CD,0}=d_{CD,1}+y+c\ \ge\ 0.0985795053\ldots .
$$
The lower bound is sharp with CD saturated at the second opening. Even a separate fixed offset cannot allow initial CD saturation. With a common ceiling the maximum deficit floor remains $g$ since $0<c<x$.

This gives a test for the [finite measured-volume bound][finite]. Take CD's measured gain $y$ and equal volumes. An independent upper bound on the reference deficit below $y+c$ excludes this calibration if the second opening is admissible under the same ceiling. A useful check is the stock of joint CD symbols. Initially there are eight, giving at most $\ln8-H_{CD,0}=0.02336709\ldots$ nats of extra door entropy at that support. The ninth becomes available when C and D cease to be neighbours. A cap based only on the initial eight symbols at the initial area therefore fails as a common objective ceiling. To establish the physical premise, C,D need a bound on the capacity of the **same** measured boundary including the admissible exterior records. The 55 counted quadruples alone give no such bound on generalized entropy.

The [paper's stationarity theorem][paper] and [Lean proof][lean] assume a two-sided differentiable fixed-volume path and saturation at its reference. Reference saturation alone does not demand finite equality. Here the active contact changes. The measured sections have a work calibration only. Identifying proper area and volume, admitting the variation, and relating entropy and area to [stress and curvature in matched frames][frames] remain open.

Run `python3 -IBS check.py` here. The [replay](check.py) checks the archive digest, all seven counts by both methods, integer entropy ratios and the numerical sharpness controls.

[four]: ../../../experiments/tidal_shape/reply_area/four/README.md
[ground]: ../GROUND.md
[finite]: ../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean#L1583-L1590
[paper]: ../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2518-L2527
[lean]: ../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52
[frames]: ../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175-L192
