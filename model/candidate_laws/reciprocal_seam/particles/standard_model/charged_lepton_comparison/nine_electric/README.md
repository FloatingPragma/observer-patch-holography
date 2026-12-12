# Can the electric reading alone resolve three charged lines?

**Yes, on a prepared nine-position circuit.** The receivers agree on one negative charge and three different sharp electric readings. Exactly one pure weak direction survives in each of three energy groups. No fourth pure direction has a sharp reading. The separation can be measured by returning to four alternating pairs after a fixed exposure. The middle fraction is **1/3** in the smallest example, compared with **0.05918764–0.05919364** for the laboratory charged leptons. None of these prepared lines identifies an electron, muon or tau. [Full receipt](readings.json) · [Laboratory comparison](../nine_tags/readings.json) · [Independent distance test](../nine_tags/README.md)

| Level 202 root | Pair path lengths | Owners on the tree | Electric work in units of 1/36 | Middle fraction |
|---:|:---:|---:|:---:|---:|
| 1569394661 | 1, 3 | 25 | 49, 67, 103 | 1/3 |
| Same nine positions, changed compensation | 1, 3 | 31 | 37, 55, 91 | 1/3 |
| 1569394669 | 2, 3 | 27 | 50, 86, 104 | 2/3 |
| 1569394670 | 1, 2 | 28 | 37, 55, 73 | 1/2 |

These are calculations on fresh copies of the registered contacts. The archives supply addresses, facing ports, signed readings and the conflict order. The experiment supplies the opening, compensation and exchanges. Only the electric factor of c4 at $\kappa=18$ contributes during each exposure. Magnetic evolution and material actions are held. All phases below are relative. The work includes the entire balancing circuit. A common energy zero and positive scale leave the middle fraction unchanged. Neither a free rest comparison nor a stable minimum under arbitrary perturbations follows from a sharp line here.

## Preparation and charge

Take site 4 as the root. Its left and right stems reach distributors. Each distributor connects to two forks at distance $d$ and each fork has two weak neighbours. The table lists addresses on the 25-owner example. Positions 0 through 8 are local labels.

| Part | Addresses in outward order |
|---|---|
| Root 4 | 1569394661 |
| Left stem | 1569394669, 1569394671 |
| Fork, sites 0 and 1 | 1569394668, 1569394657, 1569394662 |
| Fork, sites 2 and 3 | 1569394670, 1569394658, 1569394665 |
| Positive neighbours of 0, 1, 2 and 3 | 1569394466, 1569394473, 1569394577, 1569394582 |
| Right stem | 1569394682, 1569394683 |
| Path to fork, then sites 5 and 6 | 1569394680, 1569394632, 1569394635, 1569394633, 1569394634 |
| Path to fork, then sites 7 and 8 | 1569394681, 1569394686, 1569394687, 1569394684, 1569394685 |

On each fork start with a double, a vacancy on the first leaf and the intended fork occupant on the second. The root starts as a lower weak single. The four ordinary births have ranks 1, 3, 17 and 17. Afterward exchange each fork with its second leaf. The result is an alternating pair on 01, 23, 56 and 78 with the unpaired lower on 4. All 256 primary histories give the same signed expansion conditional on each of the 16 coin combinations. A record of the individual lower locations would destroy the needed coherence.

Every owner between the weak sites in this example carries a positive third except 1569394669, which holds a neutral upper. The four exterior ends also carry a positive third each. Enclosing all tree owners except the first three of these four ends gives five lowers and twelve positive thirds, a net $-e$. The three outside give $+e$. The same two readings hold at the opening and after delivery. Off-tree neighbours in the check start neutral and their incident contacts are included. No extra circulation is used. The positive stocks are prepared charge references. A colour singlet or an intrinsic spin does not follow from this count.

The [Collider replay](columns.mjs) runs the Wasm repair and exchange columns. Each endpoint swap passes along its tree route and restores the intermediate occupants, keeping the electric writes. The eight adjacent generators along 01234 and 56784 carry each of 126 words to its required word with the full field restored to the corresponding comparison. The [survey and independent field reconstruction](circuit.py) check the delivery using the actual cuts and the subtree charge sums.

## Why the separations are fixed

On an outward link with $n$ distal lowers and $b$ fixed positive thirds the signed reading in thirds is $3n-b$. This follows by summing the local Gauss readings. All links outside the tree have zero displacement. A variable word contributes no change to the positive reference. The following offsets are fixed in outward order.

| Arm | Root to distributor | Distributor to either fork | Fork to weak leaf | Positive beyond leaf |
|---|---|---|---:|---:|
| $d=1$ | 7, 7 | 3 | 1 | 1 |
| $d=2$ | 6 | 3, 2 | 1 | 1 |
| $d=3$ | 8, 7 | 3, 2, 1 | 0 | 0 |
| Held $d=3$ | 6, 6 | 3, 3, 2 | 1 | 1 |

Let $x,z$ be the two lower counts at one arm’s forks, $y=x+z$ and $\ell$ the stem length. Each pair of leaves with $t$ positives beyond each leaf contributes $x(3-t)^2+(2-x)t^2+2t$ for $t=0,1$. Add both fork paths and the stem. The resulting sum of squares above its value at $x=z=1$ is

$$
9d[x(x-1)+z(z-1)]+9\ell(y-2)(y-3).
$$

The four arm baselines in table order are 16, 16, 33 and 16. Any remaining positives lie on the third root branch and contribute their squared subtree sums. Dividing by 36 gives the work. Replacing the long arm by the held arrangement subtracts exactly 12 from the sum of squares on **all 126 words**, after including the two additional root-branch positives. The two measured gaps persist. [Arithmetic and size proof](Electric.lean)

For the size claim, consider symmetric trees of this form with two equal fork path lengths on each arm, one link per fork-to-leaf connection, an equal number $t$ of positive thirds beyond each leaf on a given arm, fixed neutral or positive internal occupants, no other side branches on the arms and no circulation. A 24-owner circuit has room only for nine positions and fifteen positives. Then the successive fork-path offsets counted inward are $2t+i$ for $i=1,\dots,d$ and the stem offsets are $4t+2d+i$ for $i=1,\dots,\ell$. Equality between the two-lower and three-lower configurations of the six-term tag requires

$$
2\left(t+\sum_{i=1}^d(2t+i)+\sum_{i=1}^{\ell}(4t+2d+i)\right)=3(1+d+5\ell).
$$

Of the 84 triples with $2d+\ell+4t\le15$ and positive $d,\ell$, only $(d,\ell,t)=(3,2,0)$ works. Two such arms need sixteen positives. This proves minimality of 25 in this class. Outside neighbours checked for quiet contacts are excluded from the circuit count.

## Which readings are pure?

Each column of the lowering test is indexed by four upper positions. Lowering one upper gives the sum of the four remaining triples. The $84\times126$ matrix has rank 84. The three disjoint [weak preparations](../weak_reactions/packing.py) have support sizes 16, 24 and 24. The first has one lower on each pair. The second has exactly one left pair with two lowers and one lower on each right pair. The third reverses these roles. On all three supports each arm has two or three lowers. Hence the two separations above the first reading are $d_L/2$ and $d_R/2$.

For each sum of squares keep only its columns in the lowering test. Its nullity counts **all** pure directions at that price. Exact rational kernels and a second elimination modulo 101 agree on every rank. On the central apparatus the first two prices have 16 and 24 columns. The third has 40 columns, of which only 24 enter its one pure direction. Each remaining group has full column rank. The [calculation](measure.py) verifies the same three survivors on all four apertures. Moving only the positive at 1569394682 to the neutral relay 1569394669 via the root leaves the total enclosed charge unchanged. Just the first line remains sharp and pure on that reference.

## A receiver that separates the gaps

Use the four leaves on one side as local 0, 1, 2, 3 and the shared root as 4. Write $a$ for the two initial alternating pairs on that side and $b$ for the six-term tag with coefficients $+1,-1,-1,-1,+1,+1$ on upper pairs 01, 23, 04, 14, 24, 34. Keep the opposite side untouched. Transpose 12 and 34. Compare $W=(01)(23)$ to idle and retain even, then compare $R=(0\ 2\ 1\ 3)$ to idle and retain odd. Here $R^2=W$. The unnormalized result in the original integer convention is $a/4+b/2$. The two flags succeed together with probability $7/16$. An additional even test on 01 selects $b$ with joint probability $3/8$. Both settings use the signed columns of the same exchange apparatus.

For the interference test keep the two terms coherent, apply $n$ electric factors with $h=1/3$, invert the initial two swaps and ask whether all four alternating pairs return. With $t=n/3$ the conditional probability on the selected input is

$$
p(t)=\frac{37+12\cos(dt/2)}{112}.
$$

At zero wait the probability is $7/16$. Dividing by this measured baseline gives the normalized return. Copying the 01 tag first leaves $37/112$. The receipt compares the formula with a sum of amplitudes over the 126 words at zero, three and six factors. The count below is the named receiver’s exposure count under the supplied schedule. No service rank sets the elapsed time.

| Setting | Raw probability | Simulated hits in 262,144 selected trials |
|---|---:|---:|
| No wait | 0.437500 | 114,685 |
| Copied tag | 0.330357 | 86,666 |
| Six factors, $d=1$ | 0.388247 | 101,119 |
| Six factors, $d=2$ | 0.285770 | 74,570 |
| Six factors, $d=3$ | 0.224287 | 58,345 |

A simultaneous 99% Hoeffding bound gives radius 0.003630 on these five simulated proportions. Their intervals are disjoint. They test the ability to resolve the predicted gaps in this finite family. Identifying an arbitrary frequency from one wait would have alias ambiguities.

## Reproduce

Release `20261203-electric-seams-v1` supplies the 10,210 camera owners. The radius-3,000 manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` and the radius-7,904 digest is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Run from the research checkout with Python, NumPy, SymPy, NetworkX, Node and the Lean environment. The second command also checks the individual camera rows on both archives.

~~~sh
module=model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.nine_electric
python3 -B -m "$module.measure" ../large-defect-collider --verify
python3 -B -m "$module.measure" ../large-defect-collider --verify \
  --archive '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
proof="$PWD/model/candidate_laws/reciprocal_seam/particles/standard_model/charged_lepton_comparison/nine_electric/Electric.lean"
(cd Lean && lake env lean -DwarningAsError=true "$proof")
~~~
