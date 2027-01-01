# How two observers read the entropy change on a payment path

**2a and 2b · OPH-15 and OW-26.** At observer 33, count the payments through its first collector door that came directly from a grant at 0. Observer 0 and observer 33 can measure this together. With three tables of work and purchases fixed, **one extra direct payment predicts all path frequencies at both doors of 33**. It predicts opposite entropy slopes on those two lists. The same calculation works with 7 or 65 in place of 33.

The signed area swept between successive working leaves prices every allowed change on this comparison. The coefficient measured on a [three-issue transfer](TURNS.md) works on the entire path list, including returns and paths of other lengths. Allowing work per buyer to change gives two precise corrections. [Registering clock reports](MONITORS.md) still leaves the older last-payment comparison ambiguous.

[Path calculation](paths.py) · [Two-book prediction](pairs.py) · [Lean implication](SweptFirstLaw.lean) · [Fixed work](paths.json.gz) · [Other matched orders](pairs.json.gz) · [Variable work](returns.json.gz)

[Omitting the middle purchase](OMISSION.md) changes the measured area comparison even when the retained work counts have the same joint distribution. Six grants suffice to restore the later paths at equal clock cost across choices.

When work per buyer varies, [pooling all paths](VOLUME.md) gives a different entropy law at fixed work volume and short frequency. [Shifting the relative timing of two leaves](OFFSETS.md) tests which outlet comparisons matter.

## Which readings are shared?

Use the Level 2 aperture, seed 2026, reversed priority, with one resident unit per home. Clear each grant before admitting the next. After warm-up at 7, 7, 33, 33, 65, 65 the next doors are all zero. The doors cycle in the following order.

| Home | Door 0 | Door 1 | Door 2 |
|---|---:|---:|---:|
| 0 | 33 | 7 | 65 |
| 7 and 33 | 640 | 640 | 0 |
| 65 | 0 | 640 | 640 |

Home 640 collects. Call the collector outlet immediately after the door back to 0 the **first** outlet, and the next the **second**. Keep the numbered terminal issue. The six resulting lists use the three leaves' own receipt clocks.

Use [directed tickets](PASSIVE.md#the-complete-passive-comparison-on-this-aperture) to match every issue to the receipt on the same edge by ordinal. Each receipt has an onward issue. An issue without such a receipt starts a grant. The four books determine exactly 51 distinct numbered paths on 216 recurrent opening and buyer pairs. The reader uses no laboratory order, clock synchronization or cuts between purchases.

Balance means the circuit visits each of these 216 pairs equally often, say $k$ times. This is a preparation. In one period each outlet has $36k$ terminal issues. With $n_p$ instances of path $p$ ending at outlet $e$, its mean return interval divided by the mean return interval for $e$ is $36k/n_p$. Both sums of cyclic gaps equal one receipt period at the same leaf. The replay checks these readings on two traversals. A clock tick need not separate consecutive issues.

## Predicting every reference count from the work survey

On [independent copies](../../../../../work_area/README.md) send 18 grants from buyer $b$ and count issues at $u$. Divide by $3\cdot18$ to get $G_{ub}$. In order $0,7,33,65$, all 54 recurrent openings give
$$
 G=\frac1{54}\begin{pmatrix}27&9&9&9\\9&21&3&3\\9&3&21&3\\9&3&3&21\end{pmatrix}.
$$
The fixed-work runs recover this same matrix from issues per buyer divided by $3\cdot54k$. The squared ranges $G_{uu}+G_{vv}-G_{uv}-G_{vu}$ are $5/9$ on the spokes and $2/3$ between leaves, giving [work volume](../README.md) $1/18$.

Let $L=3I-A$ for the adjacency matrix of the four homes, omitting collection. Then $LG=I$ and $\det L=54$. The recurrent previous doors form spanning trees toward 640, with the two collector edges distinguished. For a possible path $p$, at each visited home $u$ its first issued door fixes the preceding door and its recipient $v(u)$. These restrictions suffice. Given them, the buyer starts the same path and every later issue on it is determined in succession. Untouched doors never enter.

In the directed matrix-tree count replace each touched row by just the row of its one specified edge, $\mathbf e_u^\top-\mathbf e_{v(u)}^\top$ with $\mathbf e_{640}=0$. Multiplication on the right by $G$ leaves identity rows at the untouched homes. Expanding on them gives the balanced multiplicity
$$
 m_p=54\det\big[G_{uj}-G_{v(u)j}\big]_{u,j\ \mathrm{visited}},\qquad G_{640,j}=0 .
$$
[The enumeration](paths.py) checks all 51 determinants against both the tree restrictions and the paths themselves. Thus the reference probability at a given outlet is $q_p=m_p/36$.

## Three missing counts

Take the following tables at their balanced values. Count repeated issues each time.

* Count purchases by buyer and numbered collector outlet.
* Count issues by buyer and issuing home.
* Count issues by numbered collector outlet and issuing home.

The question of what a shorter record can hide was suggested by [Qian's parity comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/6746). Here the entries are path counts on the executable law. Exact rational elimination gives rank 48 on the 51 bins. To see the three remaining directions, let $C$ be any leaf and $I,J$ its successor and predecessor in 0's cyclic order $33,7,65$. List a path by its issuing homes. Its last payment goes to the specified outlet.

| Path | Reference count $m_p$ per copy | Signed turns $s_p$ | Change at first outlet | At second |
|---|---:|---:|---:|---:|
| $0,C$ | 6 | 0 | +1 | −1 |
| $0,J,0,C$ | 2 | 1 | −1 | +1 |
| $I,0,C$ | 2 | −1 | −1 | +1 |
| $I,0,J,0,C$ | 1 | 2 | +1 | −1 |

Every displayed exchange preserves all three tables. The three choices of $C$ have disjoint support, so these are a basis. Their amplitudes are the three direct counts in the first row at the first outlets minus $6k$. This determines the entire new histogram. The statement holds for real mixtures too, by linearity.

**How 0 and C read the count.** In 0's book select issues to $C$ which start grants. In $C$'s book select receipts from 0 immediately followed by payment to the first outlet. Match ordinal numbers on the full directed link before filtering. The intersection counts precisely the first row at the first outlet. No other book is required for that amplitude once the tables are fixed.

## A finite entropy law for every one of these changes

Project 0 onto the equilateral leaf face. Equal spoke lengths place it at the centroid. Delete 0 in a path and count successive leaf turns, assigning $+1$ for a forward step in the measured cyclic order, $-1$ for a backward step and zero for a repeat. Each directed triangle from the centroid sweeps one third of the face with its sign. Use
$$
 A_p=\frac{\sqrt3}{18}s_p,\qquad \eta=3\sqrt3\ln(3/2).
$$
This is accumulated signed work area, including repeated turns. Orientation comes from the door order. The coefficient follows already from the [three-issue odds](TURNS.md) and the difference between opposite triangles.

At each numbered outlet let $p$ now denote the distribution on its full list of paths, and $q$ its balanced reference. Subtract the reference in every $\Delta$. The Shannon entropy in nats satisfies
$$
 \boxed{\Delta H+\eta\Delta\langle A\rangle=-D(p\Vert q).}
$$
Indeed a probability increment $t$ in the displayed first-outlet pattern gives $\Delta\langle A\rangle=t\sqrt3/9$ and
$$
 \sum_x (p_x-q_x)\ln q_x=t\ln\!\frac{6\cdot 1}{2\cdot 2}=t\ln(3/2).
$$
Expand relative entropy. The second outlet has the same calculation with $-t$. Hence balance strictly maximizes $H+\eta\langle A\rangle$ on each list that changes, even if a bin disappears. One nonzero direction fixes the coefficient uniquely by first variation. Mixing fraction $\lambda$ of the displayed unit change into a balanced period gives first and second entropy slopes $-\ln(3/2)/(36k)$ and $+\ln(3/2)/(36k)$ at $\lambda=0$. Pooling the two lists cancels the linear area signal. The numbered comparisons matter.

[The Lean proof](SweptFirstLaw.lean) takes the four reference frequencies, signed turns, positivity and the exchange as inputs. It proves the identity, tangent, unique coefficient and strict inequality. The measured work, extraction of the paths and finite rank checks are separate premises verified by the readers. The Lean 4.29.1 check used the thermodynamic source dependencies in a focused build.

## What breaks when the buyer's work may vary?

Keep the first and third tables. The [rank check](paths.py) now leaves three directions in the ten bins of each first outlet and one in the seven bins of each second outlet. At a first outlet measure two more frequencies relative to all its marks, $f_1$ for a single issue and $f_5$ for a five-issue return to the buyer. Then
$$
 \Delta H+\eta\Delta\langle A\rangle+
 \ln 2\,\Delta f_1+\tfrac12\ln(3/2)\,\Delta f_5=-D(p\Vert q).
$$
At a second outlet the original equation holds without these extra terms.

Two independent first-outlet controls, together with the displayed exchange restricted to that outlet, span the three directions. Each line adds the first two paths and subtracts the last two in equal amounts.

| Paths added | Paths removed | Reference product ratio | Turn change | Flags changed |
|---|---|---:|---:|---|
| $C$ and $0,C,0,I,0,J,0,C$ | $0,C$ and $C,0,I,0,J,0,C$ | 2 | 0 | $f_1$ only, +1 |
| $I,0,C$ and $C,0,J,0,C$ | $I,0,J,0,C$ and $C,0,C$ | 2/3 | −3 | $f_5$ only, +1 |

The product ratios follow from the same survey determinants. Their logarithms give the two missing terms after subtracting the signed turns times $\tfrac12\ln(3/2)$. This proves the corrected equation by linearity of the pairing with $\ln q$. The reader also verifies it on the original constraint rows by comparing the exponents of 2, 3 and 7 separately. The independent corrections are necessary for these particular readings. The larger domain allows a change of the work matrix by buyer. The area calibration stays fixed to the independent survey.

## Can either book be left out?

We ran 33 native banks, each with two identical science periods after warm-up. The balanced orders visit each transition three or four times, giving 648 or 864 purchases per period. For each leaf the readers build a balanced order through prescribed adjacent pairs, then exchange their order in either direction.

* [Nine banks](paths.json.gz) change only 0's signed book. The complete signed books and local funding entries at the three leaves, and even the laboratory sequence of terminal outlets, agree. For $C=33$ the positive change swaps buyers $0,7$ at next doors 2200 and 2201 and $7,0$ at 2210 and 2211. The opposite change uses reversed pairs elsewhere in the same period.
* [Nine more](pairs.json.gz) change only $C$'s signed book. For each row of the path table, interchange its grant with a grant at $C$ when $C$ has both collector outlets ahead. The payment and the singleton exchange outlets. Choose the signs in the table so singleton changes cancel. All other homes' signed books and local funding entries agree.
* [Fifteen banks](returns.json.gz) give one balance and both signs of each extra control at each leaf. They confirm the two residuals above. The signed area alone misses both.

The first comparison hides the change from everyone except 0, the second from everyone except $C$, in their individual signed records. Together they prove that even given the tables **any sufficient set of books must include both 0 and C** for this amplitude. The [ticket reader](pairs.py) predicts all 51 counts from the three matches in all 18 fixed-work banks. It compares with the four-book reconstruction before inspecting the laboratory order.

The transition census supplied the orders. The determinant and entropy comparisons were planned before the first banks. The signed coefficient was identified after that comparison. The two return corrections and the missing-book tests were predictions before their respective runs.

**Scope.** The equilibrium statement concerns entropy of the shared paths and a signed sweep in a calibrated work geometry. It leaves open which variations a physical fixed-volume experiment permits, which entropy it measures and whether a proper boundary area has the same response. A direction with constant signed sweep and changing singleton frequency already separates two accounts. A gravitational prediction needs the relation to the source and independently measured clocks or ranges on those records. No benchmark grade changes here.

Run `python3 -IBS paths.py` and `python3 -IBS pairs.py` in this folder. To reacquire all 33 banks use `python3 -IB paths.py --acquire` and `python3 -IB pairs.py --acquire` in the reference environment.
