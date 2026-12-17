# Can an alternative radial calibration save the six readings?

**2a · Regions.** The [forecast check](../forecast/check.py) leaves 9 strictly increasing profiles out of 113. The other 104 contain a fall larger than 0.000167 nat. No increasing sequence of proper radii can make these 104 the responses of a positive source, even if the source extends throughout the tested region. This includes all 22 candidates selected by the original segment test, and the pair containing field 340.

**2b · Shared geometry.** With all 19 home positions held fixed and cuts free to slide between them, at most three profiles fit together. Allowing the positions and clock offsets to change while preserving **every recorded order comparison** admits all nine. The sharp minimum largest fractional change in a cut radius is **19.472149%**. The fit requires the last two added layers together to occupy at most **1.10455%** of the fourth radius. This gives a direct range test of that interpretation.

**Common compact source.** A different result holds if all relevant stress changes lie inside cut 3. No two of the 113 profiles can then share a ruler, even with independent signed moments and without any assigned distances. A single profile can always be made compatible when it increases strictly and distances are entirely free. The obstruction is agreement across profiles.

[Exact order and interval checks](recalibrate.py) · [Certificate](result.json) · [Independent tests](test_recalibrate.py)

## Inputs and scope

Use v5 job `20261216-v5-r13952-02`, [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json), SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [113 measured profiles](../forecast/measured.json) are simulated terminal tag comparisons of the same selected primary field pairs. Only field 340 and its realization belong to the archived occurrence. The [forecast replay](../forecast/test_forecast.py) includes both interval propagation and an independent sector calculation. Here each stored slope has a $10^{-14}$ numerical allowance from that interval check. The tests concern exact model means, with no finite-shot error claim.

All six sets of homes about 1113 stay fixed. Only their candidate radius labels or their common embedding vary. Home numbers add 1,597,150,000. For each case use the stated home of release, tag contrast, inside or outside report and stop on repeated contact lists. The pair identifies the alternatives at contact 11. The derivative is per unit increase in transfer probability. A list is a protocol cut. No assumed conversion from lists to elapsed time is used in the entropy calculations.

| Case | Launch | Contrast | Report | Stop | Field pair |
|---|---:|---:|---|---:|---|
| A | 1113 | 4 | in | 12 | 199,191 |
| B | 1113 | −3 | in | 23 | 198,190 |
| C | 1113 | −3 | in | 9 | 374,365 |
| D | 1113 | 3 | out | 30 | 162,150 |
| E | 1113 | 3 | out | 9 | 168,156 |
| F | 1113 | 3 | out | 14 | 231,219 |
| G | 1113 | 3 | out | 8 | 398,392 |
| H | 1118 | −4 | in | 21 | 226,214 |
| I | 1118 | −4 | out | 18 | 421,412 |

Assume conditionally that each profile is a first-order conformal vacuum ball response on a common static rest geometry. The test lets each preparation have its own radial stress measure. Source identity, proper rulers, the identification of these regional derivatives with the vacuum responses and the geometry are supplied hypotheses. Passing this test establishes compatibility. The extra choices of radius and source below used the six responses.

## Necessary and sufficient test allowing exterior shells

Use the [ball kernel and moments](../curvature/README.md) at curvature $k^2$, $X=2\tan(kR/2)/k$ with flat limit $X=R$. A positive shell at radius $r$ contributes a positive multiple of
$$
 \max(0,X-X(r)^2/X).
$$
Hence $X s$ is piecewise linear convex in $X^2$ for a finite collection of shells, and convex for any nonnegative measure. Put $(X_0,s_0)=(0,0)$. The six secants
$$
 A_i=\frac{X_i s_i-X_{i-1}s_{i-1}}{X_i^2-X_{i-1}^2}
$$
must be nonnegative and nondecreasing. Conversely put weight $A_1$ at the centre and the successive increases at $X_1,\ldots,X_5$. This reproduces all six readings. For multiple profiles the test must pass for each on the same radii.

Feasibility at any positive $k$ implies flat feasibility at the same proper radii. On each shell's exterior its response solves $L_k s=s''+k\cot(kR)s'-k^2\csc^2(kR)s=0$ with $s,s'>0$. Thus $L_0s=s''+s'/R-s/R^2>0$. This is the convexity condition on $Rs$ in $R^2$, and the outward derivative jump at the shell is positive. Summing establishes the implication. Flat exclusions here apply throughout the static de Sitter family.

### Sharp bounds on the successive ratios

Write $g_i=X_{i+1}/X_i$, $z=X_{i-1}/X_i$ with $z=0$ at the first step. For an increasing positive profile set
$$
 w= X_i A_i=\frac{s_i-zs_{i-1}}{1-z^2},\qquad
 U_i=\frac{s_{i+1}+\sqrt{s_{i+1}^2+4w(w-s_i)}}{2w}.
$$
The secant test at the next cut is exactly $1<g_i\le U_i$. Indeed the continuation from the last two cuts predicts $w g_i+(s_i-w)/g_i$. For feasible prefixes $s_i\ge s_{i-1}/z$ when $z>0$, so $w\ge s_i$. The continuation increases with $g_i$ and with $w$. Also $w$ increases with $z$ since $2zs_i-(1+z^2)s_{i-1}>0$. Thus a larger preceding ratio allows a larger next ratio. Taking the minimum $U_i$ over profiles at each step, starting at $z=0$, **simultaneously maximizes every ratio**. This proves sufficiency without a search over fits.

| Successive ratio | Maximum for all nine | Binding case |
|---|---:|---|
| 2/1 | 1.46851584 | D |
| 3/2 | 1.16117585 | F |
| 4/3 | 1.41280506 | C |
| 5/4 | 1.00988587 | D |
| 6/5 | 1.00114826 | F |

In particular $R_6/R_4\le Q=1.01104548226\ldots$ since $X$ grows at least proportionally to $R$. An independent lower bound above $Q$ rules out a shared positive explanation for D and F together with the other cases supplying the ratio constraints.

### Keeping the fitted homes

The old position of each home in the [order fit](../../join/README.md) restricts each radius to an interval $(L_i,H_i)$ between its farthest included and nearest excluded distances. The following are **all maximal compatible groups**. The examples preserve the same membership and have strictly positive secant jumps both in the flat radial test and at $k=0.1$ in the radial test alone.

| Cases | Six example radii |
|---|---|
| B, C, G | 0.772, 1.126, 1.299, 1.802, 2.114, 2.274 |
| B, G, H | 0.652, 1.025, 1.206, 1.879, 2.131, 2.274 |
| E | 0.831, 1.126, 1.267, 1.869, 1.923, 2.274 |

For exclusions intersect each successive upper bound with $H_{i+1}/L_i$ in the flat test. The resulting $H_4g_4g_5$ is below $L_6$ for A, D, F, I separately, and for BE, CE, CH, EG, EH. For CH use the following additional split. If $g_2\le1.23$ use the next bound evaluated at 1.23, otherwise $g_3<H_4/(1.23 L_2)$. Take the larger upper bound. [All nine exclusion ratios](result.json) are below one and these exclusions cover every subset outside the three examples.

### Letting the order determine allowable homes

Minimize $e=\max_i|R_i/R_i^{\rm old}-1|$ against $R^{\rm old}=(0.75,1.05,1.2,1.6,2.1,2.4)$. The bound on cuts 4 and 6 forces
$$
 e\ge \frac{2.4-1.6 Q}{2.4+1.6 Q}=0.19472148999\ldots .
$$
In flat space take the maximizing ratios above and scale to $R_4=1.6(1+e)$. The resulting radii are approximately $(0.793465,1.165216,1.353021,1.911554,1.930452,1.932668)$. The other four relative errors are smaller. The alternate integer chart in [the reader](recalibrate.py) puts precisely the original homes in each ball. Each home distance from 1113 changes by less than 15%. The positions and offsets were found numerically. Verification uses integer squared distances and the archived first-receipt windows. The [same order verifier](../../join/placement.py) confirms all 126 directed windows, 86,538 events, 2,911,504,821 comparable and 832,864,632 incomparable pairs. Moving the arrival of 1115 at 1119 one count earlier breaks both fits.

The optimum permits zero shell weights. For a strict example use $(0.79354,1.16528888,1.35307375,1.91149779,1.93038971,1.9326055)$. The maximum change is 19.4748% or less. Each shell weight exceeds $9\,10^{-6}$ both in flat space and at $k=10^{-9}$ in these units. The latter is a near-flat de Sitter example. Set a static home's polar direction from the chart and take its fitted Euclidean radius from 1113 as proper radius. The optical radial and transverse length multipliers relative to the flat polar chart are $\sec(kr)$ and $\tan(kr)/(kr)$. For radii under 6,000 these bound every separation from below by the Euclidean distance and from above by that distance times $\sec(6000k)$ using the straight chord. Even assigning each local count one unit of proper duration would change static clock differences by at most $28000(\sec(6000k)-1)$. The sum of this error and the optical error is below the fitted window margin $9\,10^{-6}$. This proves order compatibility for the example. That time calibration is illustrative. No observed lapse follows. Letting $k$ tend to zero and replacing the optimal $X_i$ by proper radii $2\arctan(kX_i/2)/k$ gives the same infimum on the positive-curvature branch.

## A ruler-independent test of compact support

Cut 3 contains both endpoints 790 and 796. If **all** of a preparation's stress increment is inside it, the four outer readings have the form $s_i=A X_i+B/X_i$. This need not hold for a source that spreads outside cut 3. Test two preparations, with arbitrary independent signed moments. For their paired readings $s_i,t_i$, the four rows
$$
 (s_i^2,s_i t_i,t_i^2,1),\qquad i=3,4,5,6,
$$
must have zero determinant. Each column is a combination of $X_i^2,1,X_i^{-2}$. The conclusion allows unknown source gains and arbitrary common radii.

**All 6,328 pairs fail**, even allowing each slope a further error of $6\,10^{-7}$ nat. The 36 pairs among the increasing nine fail with allowance $10^{-4}$ nat. The reader subtracts from the absolute determinant the allowance times an interval upper bound on the sum of all eight absolute partial derivatives throughout the error box. The remaining lower bounds are positive. A compact synthetic pair passes and perturbing one entry fails. This rules out even two shared compact interpretations under this kernel. The positive nine-case construction needs the freedom to add exterior shells.

## Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.nesting.ruler
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/nesting/ruler
.venv/bin/python -B -Werror -m "$m.recalibrate"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
