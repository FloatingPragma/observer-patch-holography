# Which Rays records fit a round sky?

**A round cap for each cumulative record reproduces the tested 20-home contact order. At 80 homes the same interpretation fails on the calibrated sky.** Each of the 480 tested corner sets fits individually. Even if centers and radii can change independently at each write, at least one of 900 transfers with a uniquely inferred sender must miss containment by at least **0.7614°**.

This is a finite test of one proposed interpretation of the [cap theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L741-L776). The theorem turns containment of proper round caps into future causal order or coincidence in a space with two angular coordinates and one time coordinate. Assigning caps to journal entries and identifying transfers with containment are separate hypotheses. Neither physical elapsed time, a third spatial coordinate nor gravity follows from this test.

The [20-home comparison](CAUSET.md) asks which spacetimes fit the order of the 120 records. Open the [offline explorer](explorer.html) locally to see how the order changes when a receiver must identify the sender.

## Replay

From the repository root run the following with Python 3.10 or later, NumPy and python-flint. [Saved results](check.json) use NumPy 2.3.5 and python-flint 0.9.0. Keep assertions enabled.

~~~sh
python -m model.candidate_laws.rays.geometry.check
~~~

The [reader](records.py) checks SHA-256 of the uncompressed JSON of all four [ring archives](../records/) for 20 and 80 homes and seeds 23122631 and 23122632. It checks both copies of each word, both 13-coordinate columns and agreement at each common address. The [verifier](check.py) uses only the archives. [Angular bounds](caps.py) use 192-bit Arb interval arithmetic. Floating-point searches choose witnesses. Every required inequality is checked again by enclosure. Last digits of displayed enclosures can vary between builds.

## What the observers compare

An observer numbers its nonempty additions starting at one. Two homes share a contact when the same two addresses occur in both first additions. The three corner labels in each opening give a triangle. The reader checks connectivity, two faces per edge, a single cycle around each corner and Euler characteristic two. On both seeds at a given size the cumulative addresses agree after write three, as do the subsequent batches of fresh addresses. The first three individual batches can differ.

Let $D(i,j)$ count contacts on a shortest path. At depth $k$, the **home ball** consists of homes $j$ with $D(i,j)\le k$. The **corner set** consists of the corners of those homes. For every tested depth the verifier checks that the cumulative record at local write $k+3$ contains exactly the addresses of this corner set. The home ball is reconstructed from contacts. Copies can come from several homes, so seeing all the words associated with a home need not identify the arrival of its complete journal. See the [receipt shell hypotheses](../../../../Lean/Geometry/ObserverReceiptShells.lean).

**Angular calibration.** Match the twelve degree-five corners by adjacency to the normalized cyclic permutations of $(\pm1,\pm\phi,0)$ with $\phi=(1+\sqrt5)/2$. At 80 homes each of the other thirty corners joins an old pair $p,q$. Assign it $(p+q)/\sqrt{2+2/\sqrt5}$. A home direction $u_i$ is the normalized sum of its three corners. These are supplied bearing conventions on the reconstructed triangulation. The test uses the same conventions across both seeds.

## Twenty homes

For a unit center $m$ and angular radius $0<r<\pi$, include a sample $p$ precisely when $m\cdot p\ge\cos r$. With centers $u_i$ the following example radii, selected after inspection in order of increasing $k$ from zero, give strict membership margins. For every pair of distinct events the verifier checks that cap containment holds exactly when $k+D(i,j)\le l$ for events $(i,k),(j,l)$.

| Samples | Radii | Caps | Ordered pairs tested | Containments |
| --- | --- | ---: | ---: | ---: |
| Recorded corners | 38°, 80°, 122° | 60 | 3,540 | 360 |
| Home balls | 1°, 43°, 85°, 127°, 169° | 100 | 9,900 | 1,940 |

## Eighty homes

All 480 corner sets and 480 home balls for $k=1,\ldots,6$ admit individual caps. Simultaneous containment from $(i,k)$ to $(j,k+1)$ along neighboring contacts requires more angular growth than the memberships permit. The numbers below are weighted means per transfer, rounded outward.

| Samples and transfers | Comparisons | Required growth at least | Available growth at most | Shortfall on some transfer at least |
| --- | ---: | ---: | ---: | ---: |
| Corners, uniquely inferred relay | 900 | 19.32254° | 18.56114° | 0.76141° |
| Corners, all contacts | 1,200 | 19.34156° | 18.80310° | 0.53846° |
| Home balls, all contacts | 1,200 | 19.49457° | 18.54601° | 0.94856° |

**Identifying a sender.** The [publication rule](../law.py#L196-L241) sends the complete local book at depth zero, then forwards only fresh keys. Intersect the sender's new batch with the receiver's next batch, then remove all keys available from other neighbors in that same round. At home 0 on write five, only 3 on write four could have supplied key (1,1). On write seven, 3 or 16 could have supplied (20,1). The restricted test uses only contacts with at least one uniquely attributable new word, 240, 240, 180 and 240 for source depths 1 through 4. On 120 of these 900 contacts every such word has several equally near starting homes. Knowing the immediate relay says little about the origin. It also leaves open whether any older word affected the fresh payload.

### How the exclusion works

Allow arbitrary centers $m_{ik}$ and radii $r_{ik}$. For a transfer from $a=(i,k)$ to $b=(j,k+1)$, containment implies

$$
r_b-r_a \ge \angle(m_a,m_b)\ge\|m_a-m_b\|\ge e_{ij}\cdot(m_a-m_b),
\qquad e_{ij}=(u_i-u_j)/\|u_i-u_j\|.
$$

**Bound the centers.** Write $m=c u-s t$ with unit tangent $t$, $s\ge0$ and $c^2+s^2=1$. For each of 64 tangent sectors find an included point minus an excluded point $v$ with $v\cdot u>0$ and $v\cdot t>F(v\cdot u)$ at both ends. Unit directions between them are nonnegative combinations with coefficient sum at least one. Thus $m\cdot v>0$ forces $c\ge C=F/\sqrt{1+F^2}$. Use $F=5$ for home balls and $4.30,3.90,5.60,3.15,5.60,4.30$ for successive corner depths.

**Sum the inequalities.** Middle homes use only new corners. All other homes are outer. For all contacts use weight 8 on edges touching middle homes and 7 elsewhere at depths 1 through 5. For the restricted comparison use the following weights per directed edge. Unlisted weights vanish. These numbers are coefficients of a proof and have no role in the law.

| Source depth | Outer to outer | Outer to middle | Middle to outer |
| ---: | ---: | ---: | ---: |
| 1 | 53 | 60 | 10 |
| 2 | 21 | 74 | 60 |
| 3 | 44 | 14 | 0 |
| 4 | 12 | 64 | 14 |

At each event put $f=\sum_j(w_{ij,k}-w_{ji,k-1})$ and $B=\sum_j(w_{ij,k}+w_{ji,k-1})e_{ij}$. Antisymmetry of $e$ gives $-\sum f r\ge\sum B\cdot m$. With $\beta=B\cdot u>0$, each right-hand term is at least $\beta C-\|B-\beta u\|$.

**Bound the radii.** An included pair requires at least half its angular separation in radius. An included convex average $x$ gives $r\ge\arccos\|x\|$. Apply the same bounds to excluded samples in the complementary cap of radius $\pi-r$. The code uses pairs for homes and triples for corners. The restricted sum also has negative $f$ at middle homes at depth three. There the mean of three excluded directions nearest $u$ has form $hu+z$ with $h>0$, giving $\cos r>hC-\|z\|$. These bounds give the maximum allowed sum on the left. Division by total weight gives the table. The shortfall bounds apply to containment with fixed directions and memberships. Other bearing calibrations, dependence between individual words and approximate containment under further refinement remain open.

## Clock control

Use the [supplied parent](../rings.py#L8-L21) of child $h$, namely $\lfloor h/4\rfloor$. Each child receives all 60 inherited words unchanged. Match receptions by address and ask whether parent and child write numbers are related by a positive affine map. At home 0 on seed 23122631 the parent and child pairs for (0,1), (0,3), (1,2) are (1,1), (2,2), (3,5). Choosing (0,4) as the third reading gives (3,3) instead. On each seed, 209,340 strictly ordered triples fit and 891,180 miss, with at least one miss at every child. These overlapping comparisons count address triples. The [third-event test](../../../../Lean/Time/ClockComparison.lean#L132-L185) requires matched events. Receiving the same word twice need not identify the same physical event. Independent timing and range calibration remain open.
