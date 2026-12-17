# A reversible link between the arrival records and a local echo ruler

[Holography](../README.md) · [Seven-receiver registration](../receivers/README.md) · [Echo preparation](../../../openwave/echo/RETURN_PLAN.md) · [15-site survey](../../../openwave/echo/survey.json) · [Calibration audit](panel.json)

**2a · Observation.** On prepared v5 paths a sender detects a change in its own return probability when another station makes a comparison, even with its answer withheld. The minimum delay across the tested routes is reciprocal. **2b · Shared geometry.** On the 15 connected stations near observer 0, 29 of the 105 pair lengths determine the entire table among metrics. It needs three additive coordinates. Each of 16 integer placements of the table, with six sites fixed, can be combined reversibly with the arrival records on all 152,773,440 shared origins. The distances agree across the placements. Some individual positions differ.

There are two steps. First recover the archived first counts in a three-coordinate code. Then calibrate that code with the local return experiment. A linear map from the original four-coordinate lift cannot do both on all 15 stations with any three-dimensional norm. We give a finite nonlinear correspondence and state where it is calibrated. Its arbitrary extension outside the local experiment supplies no physical distances there.

## Registration and clocks

Use v5 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`, joined file SHA-256 `3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387`. The [first reports](../receivers/central.json) provide the original lift and seven counts. Observer 0 is C. Each receiver counts from its own first home record. The seven first-report receivers differ from the seven local pilot sites.

For the [separate echo experiment](../../../openwave/echo/pilot.py) use fresh copies of isolated registered paths, one label 5 among labels 1, blank internal fields and the specified primary. Compare the sender's terminal charge probabilities with and without an intermediate local charge question at first arrival. Measure the first change from the sender's first completed active contact in further visits to that contact. The [survey](../../../openwave/echo/survey.py) uses all simple paths of the connected central panel. Nonzero support, first local change and conditional joint detection are distinct tests. The stored first joint and first changed times coincide on these paths. The shortest changed-return delay over routes gives the reading. These are numerical follow-ups at the survey's detection threshold. No common time origin, proper period or freely moving light signal is assumed.

[Our replay](panel.py) verifies all path names against the registration, checks all 678 reported times and computes the 210 directed minima. Opposite directions agree. The comparison is retrospective. Selection of calibration distances used the whole table.

## A minimum calibration among reciprocal metrics

Use short addresses by adding 1,597,150,000 to each number. The [29 pairs and their readings](panel.json) consist of

* 16 pairs with no third station between them on a distance-minimizing path.
* 13 pairs that cannot be extended through either endpoint without losing the distance equality.

These sets are disjoint here. For any missing pair $i,j$, let $U_{ij}$ be the shortest sum along available calibration edges and
$$
 L_{ij}=\max(0,\max_{(a,b)}[d_{ab}-U_{ia}-U_{jb}])
$$
where both orientations of every measured pair are included. Every metric extension obeys $L_{ij}\le d_{ij}\le U_{ij}$. The [integer check](panel.py) finds equality on all 76 other pairs. This also gives an uncertainty rule. With bounded errors take upper endpoints in $U$ and lower endpoints of the measured long pairs in $L$. Empty intervals reject a common metric. [Lean](Panel.lean) checks the implication when the bounds meet.

**Minimality.** For each of the 16 single links, increasing just that entry and its reverse by one gives another metric. For each of the other 13 decreasing it by one does the same. The check tests all triangle inequalities after each change. Therefore any list of exact pair lengths determining this table among all reciprocal metrics must contain each of the 29. If one assumes a specified graph or a coordinate model, this minimum need not apply.

## The seven-site linear chart

Write $x=(a,b,c,d)$ for the [original integer lift](../receivers/glue.py). Use C at zero and
$$
 e=(1,1,-1,1),\quad f=(1,1,1,1),\quad g=(1,1,1,-1),\quad h=(1,-1,1,1).
$$
In cyclic order C, $A_1,F^+,T,F^-,A_2$ have lifts $0,e,e+f,e+f+g,f+g,g$. The additional site $A_0$ has lift $h$. Assign $e,f,g$ to the three unit axes in that order. [The opposite-edge proof](../../../openwave/echo/Six.lean) requires at least three coordinates with the sum-of-absolute-differences ruler, since equality on consecutive triples allows an axis on one link to be reused only by its opposite. This is a statement about this ruler.

The family of linear maps extending the three assignments and fitting the seventh site is
$$
 z_1=\tfrac12[b-c+u(a-b)],\quad z_3=\tfrac12[b-d+v(a-b)],\quad
 z_2=b-z_1-z_3,\qquad 0\le u,v\le1,\quad u+v\ge1.
$$
Indeed the first six sites span $a=b$. The distances $\|z(h)\|_1=1$ and $\|z(h)-(1,1,1)\|_1=4$ force $z(h)$ onto the nonpositive face with sum $-1$. Conversely $(u-1,1-u-v,v-1)$ runs over that face and gives all the required distances. The kernel is spanned by $(1,0,u,v)$. All [52 directed pilot readings](../../../openwave/echo/pilot.json) match the resulting local distances. The smallest magnitude of the measured probability change there is 0.06078. The earlier receipt displays make $e$ and $e+f$ coincide or make the first step three times the second, so they need their own interpretation.

## Maximum tolerance on the registered strip

The two complete replays check $-5\le c-d\le2$ on every shared origin. [Pilot direction](archive.json) $(11,0,10,2)$ and [final direction](robust.json) $(13,0,12,4)$ each recover all 1,069,414,080 counts. The [echo team's direction](../../../openwave/echo/STRIP.md) $(9,0,9,1)$ works as well. A [symmetric choice](symmetry/README.md) instead needs a further comparison bit. The timing experiment leaves this choice open.

**Recommended for exact encoding.** For $(u,v)=(12/13,4/13)$ store integer numerators $(i,j,k)=26z$. Thus
$$
 i=12a+b-13c,\qquad k=4a+9b-13d,\qquad j=26b-i-k .
$$
For relative coordinates first add the known projected anchor. Then
$$
 b=(i+j+k)/26,\quad q=(3(i-k)+5)\bmod 8-5,\quad
 a=b+(i-k+13q)/8,\quad c=(12a+b-i)/13,\quad d=c-q.
$$
Here the remainder is nonnegative. The formula holds because $i-k=8(a-b)-13(c-d)$ and $q$ is the unique allowed difference. Take the maximum absolute difference from each original four-coordinate anchor to recover its first count. [Lean](Robust.lean) checks inversion. The six exceptional far patterns and the exact difference histogram are in [the scan](robust.json). The proof applies to the original lift only. It does not recover origin keys, slots or loads from coordinates. Preserve those separately.

**Stability.** A difference of code numerators of size at most three in each component must be zero. Their sum is a multiple of 26, and $i-3k$ is a multiple of 13 with absolute value at most 12. Thus $i=3k$, $j=-4k$, and all vanish. The difference $(1,0,1,0)$ gives $(-1,-3,4)$. Hence nearest-code recovery tolerates absolute errors strictly below $1/13$ per restored component. At equality a midpoint can be ambiguous. Decoder implementations using exact integer division expect recovered lattice points. To handle bounded noise search the integers within two numerator units per component and validate by the inverse. If the anchor also has error, include it in the bound. This is numerical tolerance of a code.

**Optimality in the displayed family on the entire integer strip.** For any $(u,v)$ in the triangle, some $1\le a\le9$, $0\le c,d\le a$, $|c-d|\le7$ obey
$$
 \max(|au-c|,|av-d|,|a(u+v)-c-d|)\le 4/13 .
$$
The [exact cover](cover.py) removes the corresponding closed hexagons from the parameter triangle. Scaling by $13\,\mathrm{lcm}(1,\ldots,9)$ makes every boundary integral. Track intervals on $u,v,u+v$. Two nonempty open intervals $(p,P),(q,Q)$ can realize every sum in $(p+q,P+Q)$, giving the exact emptiness test. [Remaining open cells](cover.json) after each successive $a$ number 3, 10, 33, 48, 73, 91, 76, 60 and 0. Boundary lines omitted during splitting are covered by closure, since a finite union of closed hexagons covers a dense subset of the triangle. An independent rational polygon clipping check also found zero remaining area after nine. The difference $(a,0,c,d)$ is realizable between two points of the strip since the difference of their two gaps can be any integer from $-7$ to 7. Their codes differ by at most $2/13$ in each component. This proves the upper bound. A smaller finite set, a side record or a nonlinear family changes the optimization.

## Why 15 stations require a second calibration

Assume any linear projection of the default lift with a norm on at most three real dimensions. Keep the same letters for the images. The survey gives unit lengths to $e,f,g,h$. Take norm-one supporting functionals at the three displacements $e+f+g-h$, $-e+f+g$, $e+f-g$ of lengths 4, 3, 3. Equality forces the following table on the first three vectors.
$$
 \begin{pmatrix}1&1&1\\-1&1&1\\1&1&-1\end{pmatrix}.
$$
Its determinant is nonzero, so the three supports separate every vector in this space. The first reads $-1$ on $h$. Site 785 has $x=2f-e-g$, and its distance to $h$ is one. The last two functionals read 2 on $x$, hence 1 on $h$. Consequently **all three** annihilate $h+f-x$. Site 1107 has lift $h+f$, so this predicts zero distance to 785. Observers instead report two visits. [Exact support equalities](Panel.lean) and [the nine measured premises](panel.json) give the contradiction. This exclusion uses linearity on this lift. It leaves other chart constructions open.

## A reversible local calibration

[The calculation](panel.py) enumerates integer placements using only the 29 lengths after fixing the six cyclic sites. Each additional site's distance to C bounds its search cube. Keep candidates satisfying the distances to the fixed six and successively test every other required pair. There are 16 placements. The 105 distances agree on every one. For example $A_0$ can be $(-1,0,0)$ or $(0,-1,0)$.

For any such placement take its 15 measured four-lifts and project them using the robust code. Six sites already agree. Swap each of the other nine codewords with the desired local point in numerator units. The [test](test_cycle.py) verifies disjointness and the inverse on all targets in every placement. These disjoint swaps define an involution on the lattice. Compose it with the linear code, and undo it before decoding. This preserves the global inverse and the minimum separation bound. Subtract the similarly transformed observer anchor for a relative chart. Record the placement identifier. For observers using different choices first undo the old assignment, then apply the new one.

This is an explicit finite calibration using matched records. The uncalibrated linear code alone gives 32 of the 105 lengths. The swaps use measured correspondences and supply no independent travel prediction outside those 15 stations. A further comparison must match the same clocks and probes to any optical, proper-time or gravitational interpretation. No change to the archived arrival order is involved.

## Replay from RER

~~~sh
d=model/candidate_laws/reciprocal_seam_v5/research/holography/cycle
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.cycle
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
.venv/bin/python -B -m "$pkg.cover"
.venv/bin/python -B -m "$pkg.panel"
for file in Cycle Robust Panel
do
  (cd Lean && lake env lean -DwarningAsError=true "../$d/$file.lean")
done
~~~

For the optional full scans set `OPH_STAGED_202` to the folder containing `v5-matched.bin`. Run `.venv/bin/python -B -m "$pkg.chart" "$OPH_STAGED_202"` and repeat with `--robust`. The file digest must match the registration. See the [join instructions](../diamonds/README.md#reproduce).
