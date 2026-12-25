# Can eight homes track one zero?

**They can predict which contact will register the change in winding, and on which collection. They cannot infer a unique number of moving zeros from these readings.** One extra pair is easy to miss. It appears at 517 thousandths of a linear interpolation in one reconstruction and is absent at 516 and 518 thousandths.

This is a test of Janus v1, the reference candidate. The final law remains open. The [two adjacent windings](PAIR.md) and [Collider](https://github.com/muellerberndt/large-defect-collider/blob/760dc06ff4b0fba1fa78df36c6a0481dc302b5aa/docs/kernel/janus-readers.js) supply the two loops, detector, preparations and original prediction for version 7. We extend that example through version 8, test the interval and check a contact reading on two larger screens.

[Plan](WINDING_PLAN.md) · [Reader](fields/winding.py) · [Experiments](winding_trial.py) · [Replays](winding.json) · [Tests](test_winding.py)

## 2a · What the detector reads

Take the 20 homes of seed 1044. At version $v=4+r$ a home holds the [seals](SPEC.md) delivered by contact distance $r$. Count each received author's own three pages once. A page reports signs $x,y$ on requested unit direction $q$. Sum $xq$ into $A$, $yq$ into $B$. The detector returns

$$
Z=(A\cdot A-B\cdot B,\ 2 A\cdot B).
$$

For two homes interpolate the two command sums linearly before applying $Z$. The same convention compares a home's successive collections. The observer sees the endpoint reports. The detector and interpolation are analysis choices. Its two components are exact in $\mathbb Q(\sqrt5)$ and do not require spatial coordinates for the homes.

Follow the ordered loops $L=(0,1,3,4,2)$ and $R=(0,2,8,9,5)$, including their closing edges. The winding $W$ counts signed crossings of the positive real ray around a loop. The contour must avoid the origin. On each directed contact $ij$ compute the winding $J_{ij}$ of the four readings

$$
i_v,\quad j_v,\quad j_{v+1},\quad i_{v+1}.
$$

The single-home segments cancel around a loop. Thus $W_v-W_{v+1}=\sum J_{ij}$ whenever the contours are defined, and $J_{ji}=-J_{ij}$. This is an identity of the detector. It assigns no mechanical interpretation to $J$.

## 2b · A prediction from eight collections

Pool the eight homes' version 6 collections. They contain eighteen distinct seals. Check every shared copy. Two first pages in their receipts are absent from the eighteen authors' own pages. They must name two more authors since there are only twenty. Use those first pages as temporary names. Each other prefix matches a unique known author by the reciprocal receipt. The two missing authors each have two known contacts. The third contact must join them since the graph is simple and trivalent. Propagating the resulting sets of authors gives the lists that the eight homes must see in the next two collections.

The receipts fix 59 pages. The previous decision of the remaining author fixes its input. Enumerate the 144 possible request and probe pairs. They give 44 distinct legal last pages. For each completion compute the two loops, all ten directed contact readings on each step and the individual counts at the next two versions. Compare with the actual later collections only after finishing this enumeration. The reader uses the [reference prefix match and legal page list](fields/pair.py). The tests run all 144 last inputs on each preparation. Every input book of the forecast remains identical. The received command tables through version 8 agree with the corresponding forecast in all 288 settlements.

| Preparation | Version 6 | Version 7 | Version 8 | Only nonzero contact readings |
| --- | --- | --- | --- | --- |
| Original | +1, −1 | +1, −1 | 0, 0 | 7 to 8, $J_{20}=+1$, $J_{02}=-1$ |
| Reverse author 2's third probe | +1, −1 | 0, 0 | 0, 0 | 6 to 7, $J_{20}=+1$, $J_{02}=-1$ |

For **each** preparation all 44 alternatives agree on the forecast. At every listed endpoint the five triangulations of each convex pentagon using its vertices alone give one simple zero of the indicated sign if the index is nonzero, and none otherwise. This finite implication withholds the last page. We knew the published example when designing it. It is a reconstruction test, with no error bar from sampling 44 alternatives.

### Do the individual zeros persist?

Interpolate from version 6 to 7 with the same fraction at all five homes. Within each triangle interpolate commands affinely. There are five ways to triangulate a convex pentagon. Each joins one vertex to its two nonadjacent vertices. Keep the chosen triangulation fixed throughout.

* For $L$ one positive zero persists throughout, in all five triangulations.
* For $R$ one negative zero persists throughout in four triangulations. The fifth uses the diagonals from 5. At fraction $517/1000$ its triangle $(5,0,2)$ has one negative zero and $(5,2,8)$ has one positive and one negative. There are no others. All five agree on a single negative zero at $516/1000$ and $518/1000$. Winding remains $-1$ throughout.

Both the [reference core counter](fields/cores.py) and the [independent calculation](fields/winding.py) give the same three sets of counts. This realizes the [possible cancellation](PAIR.md#what-persists-between-readings) while preserving the original boundary result. The intermediate fractions are reconstructions. There is also a counterexample using just the recorded versions. Compare home 5 at version 7 with the other four homes of $R$ at version 6. The fan from 2 gives three zeros. Each other fan gives one. All five vertices and all five boundary curves agree. In the 32 endpoint selections for $R$ this happens exactly when 5 has advanced, 2 and 9 have stayed at 6, and 0 and 8 take either version. All 32 selections agree across fans for $L$. These choices are compatible with delivery dependencies. Once every home has collected version 6, each is eligible for version 7. There is no global clock that selects one cut. A rule for comparing equal collection numbers is itself insufficient to determine what happens between collections.

## 1 · What can affect another answer?

In Janus, replacing one private probe $u$ by $-u$ reverses both signs and preserves $w=xy$ and the next direction $wq$. Induction leaves all subsequent fresh replies of that author unchanged. Each other author's replies use its own input, questions and probes. A receipt from this author can change the copied record. It cannot change a different author's fresh response under the fixed preparation. After sealing there are only deliveries. This is a restriction on this rule and this intervention.

Replaying all 60 single reversals from seed 1044 changes the winding pair in 37 cases at version 6 and 38 cases at version 7. Every reversal changes exactly one of the 60 original pages. All other fresh pages agree. A detector can read a transported copy of a sign. Establishing an interaction would require a further response that depends on what arrived. Nothing here identifies an electron, supplies elapsed time or measures mass.

### Check the whole screen

Recover each home's three contacts in order by matching the received prefixes and reciprocal receipts at home 0's final collection. Turn to the next slot at every arrival, using each directed contact once, to trace the corner loops. Compare consecutive collections from version 4 to the end at every corner. The two 80-home screens use the published opening and an additional booking reserved in the plan. The four settlements have unique reciprocal matches. Three eligible schedules give the same journals on each preparation.

| Homes and preparation | Defined comparisons | Contour hits zero | At least one nonzero contact | Several nonzero contacts | Same nonzero winding with a nonzero contact / all same nonzero |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20, seed 1044 | 58 | 2 | 15 | 3 | 0 / 4 |
| 20, changed probe | 54 | 6 | 11 | 3 | 0 / 1 |
| 80, seed 20261224 | 456 | 6 | 85 | 26 | 2 / 13 |
| 80, seed 14253500 | 456 | 6 | 114 | 40 | 5 / 17 |

All 1,024 defined comparisons obey the signed balance. Twenty comparisons touch a zero. The same contact may spoil more than one comparison. These counts describe the stated openings. No independence of adjacent corners or successive collections is assumed.

## How to verify the interval

The reader folds opposite ports into six signed coefficients and uses the native Gram table scaled by $\sqrt5$. Let $B$ be the symmetric polar form of the scaled detector. Use integer coefficient pairs for $a+b\sqrt5$. Every sign is exact by comparing squares when the two terms oppose.

1. **Check the contour.** On commands $p,q$ put $a=B(p,p)$, $b=B(p,q)$, $c=B(q,q)$. A zero is a zero of $a+2tb+t^2c$ on the nonnegative axis including infinity, with $t$ the ratio of the two weights. Check the endpoints first. If $[b,c]\ne0$ for the two-component determinant, the only possible $t$ is $-[a,c]/(2[b,c])$. It must be positive and satisfy $[a,c]^2=4[b,c][a,b]$. Otherwise check collinearity and the sign and discriminant of the scalar quadratic. On a clear arc subdivide its three quadratic coefficients at the midpoint until each part is in an open coordinate half-plane. The chord then gives the same signed crossing count. An undecided subdivision stops the calculation.
2. **Count simple zeros at a fixed fraction.** On a triangle with vertices $p,q,r$ the columns of the derivative at command $x$ are $2B(x,q-p)$ and $2B(x,r-p)$. Each is a convex combination of its vertex values. If all pairwise determinants between the two sets of columns have one strict sign, all zeros are regular and have that sign. The winding of the triangle then gives the count with sign. A triangle whose pairwise polar values lie in one open coordinate half-plane contains no zero. Subdivide undecided triangles into four and require clear counting contours. An unresolved test cannot certify a count.
3. **Prove persistence.** For a common interpolation fraction, $x$ lies in the convex hull of six commands at the two ends of a triangular prism. Each side vector lies in the segment joining its endpoint values. Bilinearity gives the same sign test using all pairings, including cross terms. Split space and fraction as needed. Check the outer boundary separately by enclosing bilinear mixtures on each contact. The [receipt](winding.json) counts successful leaves for each boundary and triangle. Triangles are in combinations order along the loop. The only omitted prism is $(2,8,5)$, the explicit counterexample.
4. **Join the pieces.** At a zero on an internal diagonal the two incident triangles agree on the edge. Nonsingular derivatives of equal orientation map their two sides locally to opposite sides of the common image edge. Such a zero has local degree of that sign and is locally unique. The vertices are on the clear boundary. With all local degrees of the same sign, outer degree of magnitude one forces a single zero. Its location varies continuously by compactness and uniqueness. This argument applies separately to each certified fan.

## A four-reading comparison

[Six homes on loop 420](LOOP420.md) give a contrasting result. One continuous zero survives changes of triangulation on a regular hexagon, or bounded differences in progress on a fixed triangulation.

## Replay

Run from the OPH root with the model dependencies. For the last command pass the kernel directory of [Collider commit 760dc06](https://github.com/muellerberndt/large-defect-collider/tree/760dc06ff4b0fba1fa78df36c6a0481dc302b5aa/docs/kernel).

~~~sh
python -m model.candidate_laws.janus.winding_trial
python -m pytest -q model/candidate_laws/janus/test_winding.py
node model/candidate_laws/janus/winding.mjs /path/to/large-defect-collider/docs/kernel
~~~

The [receipt](winding.json) records the Janus page and collection digest and SHA-256 over all corner readings in version order, then by least starting directed contact. Each entry contains the initial version, loop, two windings and directed contact readings, or a null result on a contour zero. The [Collider comparison](winding.mjs) verifies four pinned source hashes, both digests per run, the three intermediate fractions and all 64 choices of endpoint versions. The Collider leaves a contour unresolved there when subdivision fails. OPH independently checks the exact zero condition. The forecast lists $L$ then $R$, with the earlier step first in each. Zero counts are positive then negative. No Collider code or reference repair has been changed.
