# One local receipt count and three shared coordinates

[Reconstruction overview](../README.md) · [Surface comparisons](SURFACE.md) · [Campaign](../../../cloud/RESULTS.md) · [Inside-out map](glue.py) · [Reconstruction receipt](glue.json) · [Dimension proof](FourReadings.lean) · [Change of observer](InsideOut.lean) · [Independent audit](../clocks/audit/README.md)

**2b · What the seven observers can reconstruct.** They pool the first reports of the same 152,773,440 origins. Each can keep its own version number and three differences that transform by a fixed translation between receivers. On a specified side of the reconstruction those four numbers recover the whole seven-version report. All **1,069,414,080** entries return exactly. This is a finite representation of the comparison table. The launch label stays with the record. It is possible for different labels to have the same coordinates.

**What is forced.** If the count from every shared origin to every receiver is the distance between two points in a single real normed space, exactly four dimensions suffice and fewer are impossible. If the code then reserves a common one-dimensional direction for changes at fixed spatial readings, the linear quotient has at least three dimensions. Here it has three. The norm premise, quotient rule and orientation are choices. A finite table by itself has no such dimension bound for arbitrary encodings.

**What the comparison leaves undecided.** With the same local unit, receiver C and receiver B can have any separation between 2 and 837 in a family of exact reconstructions. This interval is a demonstrated ambiguity. Its endpoints need not be sharp. An independent physical range comparison has work to do even after a full table has been reconstructed. These first receipts report enrollment and initial loads, which the competing primary tie laws share.

## The records

Use v5 run `20261216-v5-r13952-02`, Level 202 radius 13,952 with 96 halo rings, seed 2026120202 and shot 0. The [run manifest](../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. A name here is the published offset in that chart. Each observer starts with its own home record and counts productive local comparisons. It records one initial load and first supplier slot per origin. The issuer label matches reports across observers. The experiment supplies no shared start time, flight duration, position in a prior spacetime or angle calibration.

| Receiver | Name | Role |
|---|---:|---|
| C | 1597151118 | Observer 0 |
| A₀ | 1597151106 | C's slot 0 |
| A₁ | 1597151119 | C's slot 1 |
| A₂ | 1597151113 | C's slot 2 |
| B | 1565594273 | D = 3,728 counts from C |
| B⁻ | 1565594284 | D − 1 counts from C |
| B⁺ | 1565594275 | D + 1 counts from C |

The [reader](stream.py) checks the seven compressed inputs, every decoded row digest, versions through the respective stops, all 49 named exchange entries, membership and load equality. It uses the v4 file reader for the unchanged binary layout. All measured records come from the v5 run. The shared table contains each of the seven receiver names. Distances between two other names are unspecified.

For one origin write $r=t_C$, $b=t_B$, $p_i=(r+1-t_{A_i})/2$, $k=\sum p_i$. On this overlap each $p_i$ is 0 or 1. The three flags give the earlier suppliers. The [first-port check](near.json) withholds C's reported port and returns the lowest leading slot, or the home marker at zero. It matches all 284,031,758 four-way reports, including the smaller seven-way overlap. Swapping the first two priorities changes 46,272,347 answers. C alone recorded 284,099,809 entries. The two incomplete four-way shells are 13,951 and 13,952. This checks a consequence of the registered delivery convention.

### What is missing from a single local star

The two keys 1363777926 and 1365250632 give identical nearby readings. The four versions are (7261, 7262, 7262, 7260), the slots are (2, 2, 0, 1) and the load is 0. B records **8,999** and **9,643**. No function of just these nearby fields reconstructs both. At radius 5,854 with only slot 0 leading, 5,610 records give 2,405 distinct B versions. This is the largest menu among the 55,443 occupied radius and flag cells. A common fixed-length supplement to those two fields needs 12 bits for B's version. Twelve suffice given the menu for each cell. This does not count the cost of that dictionary, and excludes the identifying key from the predictor. [Full survey](survey.json)

### A direct local chart

Try sums of absolute increments. Put C at zero and each neighbour at a coordinate unit vector. For nonnegative $x$ of coordinate sum $r$,

$$
\|x-e_i\|_1 = r+1-2\min(x_i,1).
$$

Thus $x_i=p_i$ for $p_i<1$, and $x_i\ge 1$ for $p_i=1$. These conditions together with the sum characterize the entire nonnegative fibre. Share $r-\sum p_i$ among the fully capped slots, with no surplus allowed if all slots are uncapped. Equal shares give a reproducible convention. At C all entries vanish. A signed coordinate convention would permit additional alternatives. [Local identities in Lean](ReceiptCuts.lean)

On the [complete small spheres](spheres.json), every trivalent centre uses the same rule, including the half-step $p_i=1/2$ when the adjacent observer sees the same count. The three neighbours come from the centre's unit records. Their slots calibrate the ordering. The higher versions give a separate port test.

| Level | Trivalent centres | All common comparisons there | Half-step present | Centres requiring three additive directions |
|---|---:|---:|---:|---:|
| 1 | 53 | 4,240 | 1,499 | 39 |
| 2 | 205 | 64,985 | 11,912 | 118 |
| 3 | 845 | 1,079,910 | 96,189 | 670 |
| 4 | 3,557 | 18,186,941 | 806,070 | 3,088 |

Every one of the 19,336,076 comparisons passes the four-distance and port checks. The last column counts centres with some origin leading through all three neighbours. For such an origin Z, each neighbour lies on a shortest C–Z interval. Orient the coordinates towards Z. Pairwise neighbour distance two forces disjoint nonempty supports, hence at least three axes for a sum of absolute increments. The same argument applies to B in the large panel. The finite test leaves other centres unclassified.

### Where additive lengths fail

The [seven receivers](survey.json) alone fit three additive coordinates. Take $B=(1862,1000,866)$, B⁻ one step back in the first coordinate and B⁺ one step ahead in the second.

When other origins are included there is an exact test even if arbitrarily many additive coordinates are allowed. Define
$$
q_h = (r+D+h-t_{B_h})/2,\qquad h\in\{-1,0,1\}.
$$
Here $B_0=B$. The C–A intervals are disjoint unit blocks inside the C–B⁻ interval, itself inside the C–B and C–B⁺ intervals. For arbitrary signed coordinates $q_h$ is the sum of lengths where the oriented intervals from C towards the origin and towards $B_h$ overlap. The overlap with each C–A interval is $p_i$. Consequently
$$
0\le q_{-1}-k\le D-4.
$$
The other bounds are $0\le q_h\le\min(r,D+h)$ and successive differences in $[0,1]$. They pass on all rows. Conversely, when all bounds hold, represent each origin in the same seven coordinates by
$$
(p_0,p_1,p_2,q_{-1}-k,q_0-q_{-1},q_1-q_0,r-q_1).
$$
The first three axes hold the neighbours. B⁻ has entries $(1,1,1,D-4,0,0,0)$, B adds one on axis five and B⁺ adds one more on axis six. The coordinate sums of absolute differences return the seven counts. This proves necessity and sufficiency on the specified partial table.

**4,815,839** rows have $q_{-1}=1$ with slots 0 and 2 leading. None crosses the upper bound. For origin X = 1444937728, even a five-name check suffices. In a single binary cut, the sum of distances within the groups $\{C,B^-,X\}$ and $\{A_0,A_2\}$ cannot exceed the sum across them. [Lean](ReceiptCuts.lean) enumerates the cut and sums it with arbitrary nonnegative weights. On any finite set every real coordinate splits into threshold cuts weighted by successive gaps in its sorted values. The observed sums are 18,404 and 18,402. Even perturbing all ten measurements separately requires a maximum error of 0.2 count or more.

## Four is the exact minimum for one fixed norm

**Lower bound.** [Lean proof](FourReadings.lean) · [Witness extraction](four.json). Translate C to zero in an arbitrary real normed space. Write $a,b',c$ for A₀,A₁,A₂, and $z$ for B. The following are the only extra origins needed.

| Name | C | A₀ | A₁ | A₂ | B |
|---|---:|---:|---:|---:|---:|
| X = 1426063360 | 9,131 | 9,130 | 9,132 | 9,132 | 7,395 |
| Y = 1378093056 | 11,901 | 11,902 | 11,900 | 11,900 | 10,237 |

For a vector $v$, take a supporting linear functional $f$ with $f(v)=\|v\|$ and $|f(u)|\le\|u\|$ for every $u$. A support for $z$ gives 1 on all three neighbours because each saves one count towards B. A support for $Y-a$ gives $(-1,1,1)$ on the neighbours and at least $11901-10237=1664$ on B. These two functionals separate $a$ from the span of $b',c$. The latter are distinct with the same nonzero first reading, hence independent.

Suppose $z=u a+v b'+w c$. The two supports give $u+v+w=3728$ and $-u+v+w\ge1664$, so $u\le1032$ and $v+w>0$. Supports for $X-b'$ and $X-c$ give $(1,-1,s)$ and $(1,t,-1)$ with $|s|,|t|\le1$. Both read at least $9131-7395=1736$ on B. Therefore
$$
v+704\le|w|,\qquad w+704\le|v|.
$$
Since $v+w>0$, the larger coefficient is at least the absolute value of the smaller. This is impossible. The four vectors $a,b',c,z$ are independent. There was no assumption about the distance between X and Y.

**Upper bound.** Put the maximum absolute difference norm on four real coordinates. The [first construction](four.py) verifies all rows. The [signed construction](glue.py) below has the additional property needed for each observer to decode a three-coordinate view. It also verifies all rows. No unmeasured pair distance enters either construction. The [box audit](../clocks/audit/README.md) independently checks feasibility, including versions of the construction where distinct real positions can be assigned by an added convention.

## The inside-out map

Put C at zero. Each A is $(1,1,1,1)$ with the entry in its own slot, numbered 1 through 3, changed to $-1$. The far points are
$$
B_h=(D+h,D-3+h,D-4-|h|,D-4-h).
$$
The inputs are the four near counts, B's count and the ingress slots at B and B⁺. Match keys before applying the rule. A home slot at B gives case 0. Otherwise slot 1 at B gives case 1. Otherwise slot 1 at B⁺ gives case 3. All others give case 2. The rule was identified retrospectively. It reproduces the two omitted versions on this archive. A fresh panel is required for a prospective test.

| Case | $t_{B^-}$ | $t_{B^+}$ | Count |
|---|---:|---:|---:|
| 0 | $b+1$ | $b+1$ | 1 |
| 1 | $b+1$ | $b-1$ | 2 |
| 2 | $b-1$ | $b+1$ | 152,773,434 |
| 3 | $b-1$ | $b-1$ | 3 |

Write $m=\min(r-2,D-4)$. For $b=0$ take B. For $b=1$ take B⁺ in case 1 and B⁻ in case 2. The remaining codes $x$ are as follows.

| Report | Four entries |
|---|---|
| Case 2, $k<3$ | $(D-b,r-2p_0,r-2p_1,r-2p_2)$ |
| Case 2, $k=3$ | $(r,D-3-b,m,m)$ |
| Case 1, $b>1$ | $(r,D-2,D-4,D-4-b)$ |
| Case 3 | $(r,r-2,D-4-b,D-4)$ |

For receiver with code $a$, put $y=x-a$ and $v_i=y_i-y_0$ for $1\le i\le3$. Let $M(v)$ and $m(v)$ be the largest and smallest of $0,v_1,v_2,v_3$. At the near receivers $\max y_j=t_a$ and at the far ones $\min y_j=-t_a$. At all receivers $\|y\|_\infty=t_a$. These are **checked premises** of [the Lean inverse](InsideOut.lean). Each observer recovers
$$
y_0=\begin{cases}
t_a-M(v)&\text{near},\\
-t_a-m(v)&\text{far},
\end{cases}
\qquad y_i=y_0+v_i.
$$
Adding $a$ then returns the shared code. At observer $b'$ the spatial reading is $v+P(a)-P(b')$ with $P(x)_i=x_i-x_0$. The changes compose exactly. Each version has an allowed three-dimensional ball
$$
\rho(v)=\tfrac12\bigl(M(v)-m(v)\bigr)\le t_a.
$$
Indeed the recovered extremum enforces one side of the bound. The opposite side holds exactly when the spread is at most $2t_a$. Equivalently $\rho$ is the least infinity norm over choices of the common additive offset, attained by centring the two extrema. Its unit ball is a convex polytope. The direction of a nonzero vector can be recorded by two ordinary angles in the chosen coordinate frame, with radius $\rho$. This angular convention adds no measured bearing.

The sets of allowed codes are nested as the count increases. At C, only four recorded points including home saturate the outer bound in this placement. The data do not fill a continuum, and the growth of this region does not imply that the separations of any two bodies grow. A clock that reports a new entry supplies an order. Its proper duration requires calibration.

## A distance that the records cannot determine

Make a second construction by replacing the third entry of $B_h$ by $D-1674-|h|$. For other origins change only entry 2, counting from zero. If slot 1 leads, replace that entry by $\min(r-2,D-1674)$. In case 3 set it to $D-1674-b$ instead. The three far anchors use their specified entries.

For each of the 1,069,414,080 comparisons, [the check](glue.py) verifies the same count bound on both assignments and a common signed coordinate attaining that bound. Convex combinations preserve the inequalities and the equality in that coordinate. Thus the full segment gives consistent charts. The three near neighbours keep quotient radius one. The separation from C to B is
$$
\rho(P(B))=\tfrac12\bigl(4+1670\lambda\bigr),\qquad 0\le\lambda\le 1.
$$
The C to B receipt stays 3,728 throughout. A spatial ruler calibrated on just the three near neighbours cannot remove the ambiguity. Under the additional physical hypothesis of unit speed and stationary reciprocal propagation in this quotient metric, a prompt return after deducting turnaround would take $4+1670\lambda$ clock units. That comparison would determine the parameter within this family. No such propagation assumption went into the decoding.

There are two distinct issues. The [orientation check](atlas.json) in the first placement needs a choice of signs per component. The second placement used for the inside-out theorem needs only the two receiver classes. Even there, the point corresponding to 1597151115 can occupy the position of A₂ at a different receipt count. [Changing the far anchors](../clocks/audit/README.md) permits distinct placements. Assigning positions from otherwise unmeasured key fractions establishes existence and adds no physical information.

## Reproduction

The archive receipts belong to one run. From the research repository root use Python with NumPy 2 or later. The large input directory holds the seven home journals. The joined stream, index and contact files together require about 9 GB of temporary disk. Allow another 2 GB for the optional full prefix test. Use an empty directory for the joined stream and index.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.receivers
input="$observations/level202-r13952"
scratch=$(mktemp -d)
python -B -m "$pkg.stream" "$scratch/rows" --input "$input/journals"
python -B -m "$pkg.near" --input "$input/journals"
python -B -m "$pkg.spheres" --input "$observations"
for step in assess axis four atlas glue central
do
    python -B -m "$pkg.$step" "$scratch/rows"
done
python -B -m "$pkg.contact_files" "$scratch/rows" "$scratch/layout" --input "$input/material"
python -B -m "$pkg.contacts" "$scratch/rows" "$scratch/layout"
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/receivers
cd Lean
lake build Mathlib.Analysis.Normed.Module.HahnBanach Mathlib.LinearAlgebra.Dimension.Finite
for src in ../model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/*.lean
do
    lake env lean -DwarningAsError=true "$src"
done
```

The joined stream has SHA-256 `3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387`. The Lean theorems take the measurements as hypotheses. The archive readers check them separately. Exact integer results have no sampling error on the archive. Extrapolating across seeds, clocks, laws or additional observers requires new evidence.
