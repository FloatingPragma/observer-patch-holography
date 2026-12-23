# The finite A1 architecture of Return Vote

[Law](README.md) · [Three premises](../../../docs/BASIS.md#the-three-premises) · [Requirements](../../candidate_laws/REQUIREMENTS.md) · [Checker](architecture.py) · [Controls](test_architecture.py)

**A1 holds on the specified 20-home and 80-home apparatus and their refinement.** Take the cell, actuator, detector and service protocol as builder choices. The checks below identify their interfaces, the common record at each overlap and the oriented spherical support. This is a finite construction. Selecting an architecture from other possibilities, extending it through level 202 and identifying the final OPH law remain separate questions.

## What a home reads

The [carrier](../../executable_model/carrier.py) numbers local port $i$ of home $h$ by $12h+i$. Each home retains the 30 internal seams of the [oriented cell](frames.py) with its 20 faces. The [boundary test](test_boundary.py) checks the port relabeling against [CoreAxioms](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L104-L126). Three distinct ports also have external seams. A seam between homes $g,h$ specifies both local gateway numbers. It corresponds to a common triangle side with endpoints $a,b$. The two directed contacts have opposite authorship, one at each endpoint. [Issuing the addresses](law.py) preserves an inherited key even when the far end of its side becomes a midpoint.

The [boundary test](test_boundary.py) also follows the relabeling into the actual axes used to choose votes. Each of the 20 oriented triples has positive determinant by interval arithmetic. All 60 proper turns preserve the directed face cycles. Reflecting one coordinate preserves all pairwise angles and fails the orientation check.

The two integer arrays in the [instrument](instrument.py) specify the complete generator for every real twelve-component strength vector. At exposure $t$ the action is $\exp(tD(v))$ on $\mathbb C^{13}$. The [calibration](CALIBRATION.md) and [algebra calculation](GAUGE.md) establish a faithful real-linear skew-Hermitian response closed under all brackets. The vote calls the same command on signed unit settings. The numerical evaluator `act` approximates the exponential. [Interval bounds](CALIBRATION.md#readback-and-replay) certify the rounded readings for every signed command used by this repair. The [precision control](CALIBRATION.md#precision-of-the-command) explains why the exact coefficients matter. A finite collection of rounded readings alone leaves other continuous extensions possible.

For the [carrier interface](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L117-L126) take the local control data, incoming messages, proposal stream, stage and journal as the data on which a scheduled instruction acts. The [repair](law.py) compares two proposals, measures two signs, circulates votes, retries or commits, and forwards new records. Fixing the input packets and the draw stream fixes each instruction. A committed address holds both authors' two-column words in the common chart. The record is the accumulated book. The checkpoint at local addition $n$ is `law.read(log[:n])`, including the empty initial book. A local addition contains at least one new address. A gap in service contributes no extra tick.

At a gateway, `readback` restricts the checkpoint to addresses belonging to the two endpoints of its side. An absent entry is still pending. A port without an external seam has an empty exchange page and retains its actuator response. Thus each side has one typed [comparison page](../../../paper/reality_as_consensus_protocol.tex#L177-L194). The checker recomputes every internal edge, gateway and marked chart. Moving one gateway to an unused port fails even when all neighbouring homes stay the same.

## The source of the overlap nerve

Use the local record **after the two corner exchanges, before export**. At a corner of degree five or six, a home begins with the two adjacent addresses. Two exchanges in each direction suffice to reach the entire cycle. Hence its local patch contains exactly the keys of its three corners. Every corner has keys and different corners have disjoint key sets. Intersecting patches therefore share exactly the records on the intersection of their triangles. Later forwarding preserves the source addresses. Replacing these local patches with the final replicated books would make every home overlap every other one.

At each shared corner, the chart at each home is a proper port permutation. Moving a column from chart $F$ to $G$ reads entry $F^{-1}(G(i))$ at slot $i$, preserving the scalar. Through a third chart the middle permutations cancel. [The checker](architecture.py) verifies every ordered triple with distinct slot markers and compares the actual local pages in each archive. Non-neighbouring homes at one corner can perform this comparison by composing moves along the corner.

## An oriented map of degree one

Keep three objects distinct as in [FederationSupportShadow](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L139-L157). The native federation supplies the external seams. The nerve $N$ consists of all nonempty home families sharing a corner, obtained as subsets of the actual short circuits. The support $K$ is the oriented triangulated sphere in the [atlas](screen.py), with home triangles $T_h$. Its seed is the oriented icosahedron. The checker reads the pinned native carriers, verifies the stars of all corners against the circuits and checks winding by exact determinants on the stored binary coordinates.

Use the barycentric subdivisions, whose simplices are chains of nonempty faces. A home gives the vertex $\{h\}$ of the nerve and hence the barycentre of its triangle. Define on subdivision vertices

$$
b(S)=\bigcap_{h\in S}T_h,\qquad
s(F)=\{h:F\subseteq T_h\}.
$$

Both maps reverse inclusion, so they act simplicially on chains. The checker verifies $bs(F)=F$ and $S\subseteq sb(S)$ everywhere. In particular $sb$ is an order-preserving closure. The pointwise inclusion gives a homotopy from the identity to $sb$ on the order complex. Indeed the vertex maps at times 0 and 1 together are monotone on the product with the ordered pair $0<1$, giving the usual triangulated prism. Thus $s$ and $b$ induce inverse maps on homology.

Orient the support by its face table and its six signed vertex-edge-face flags per triangle. Lifting that integer fundamental chain by $s$ gives the nerve generator. The checker cancels every boundary edge in each chain and verifies that $b$ sends the lifted chain to the original with coefficient **+1** on the oriented surface. The nerve itself can have simplices of dimension greater than two. The degree concerns its oriented two-dimensional homology class.

## Refinement in both directions

Every fine home $h$ belongs to parent $\lfloor h/4\rfloor$. Infer each new midpoint from its two old neighbours. For a fine face $F$, let $p(F)$ be its least containing old face, the union of the old carriers of its vertices. For a fine nerve family $S$ take the parents of **all** fine homes at the common face,

$$
q(S)=\{\lfloor h/4\rfloor:h\in s_1 b_1(S)\}.
$$

[`Bridge.coarsen(family)`](architecture.py) computes this map of the support using the actual issued contact addresses. Each home's patch comes from the first components of its authored keys. Intersect those patches and find every fine home containing that intersection before taking parents. Computing both sides on every family gives $q(S)=s_0p b_1(S)$, hence $b_0q=p b_1$ and $q s_1=s_0p$. These vertex equalities extend over the chains. The coarsening sends the fine fundamental chain to the old one after dropping degenerate flags. Taking parents of $S$ directly fails **120** times. For example children 0 and 1 share only a midpoint. Their single parent would give a triangle where the midpoint requires an edge.

Forward, use the geometric subdivision $j:|K_0|\to|K_1|$ preserving each point of the parent triangle. The nerve refinement $s_1 j b_0$ then satisfies $b_1(s_1 j b_0)=j b_0$. The checker locates each fine flag by barycentric coordinates in its parent, with integer denominator 12. Each old flag receives four fine flags, each with positive relative area $1/24$ of the parent triangle. At unchanged levels use identity maps. These are commuting squares. The two nerve maps need only be inverse up to homotopy.

**Word refinement is a separate operation.** [`law.issue`](law.py) keeps all 60 old directed addresses at their inherited vertices with both authors' parent identities. With coupled draws, the [replay](run.py) compares their measured words across levels. New midpoint records are additional measurements. The support map alone predicts no new word.

## Reproduce the checks

| Homes | Internal seams | External seams | Corners | Nonempty nerve simplices | Oriented flags | Ordered triple comparisons |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 600 | 30 | 12 | 302 | 120 | 720 |
| 80 | 2,400 | 120 | 42 | 1,982 | 480 | 4,320 |

The [four archives](records/) for seeds 23123001 and 23123002 provide 2,080 nonempty checkpoints. The checker pins the uncompressed SHA-256 digests, decodes the paired words, checks every prefix against an independent accumulation, compares every local intersection and checks final delivery. Including 200 empty initial checkpoints, the checker compares **27,360 port pages** to the independently restricted book. The three gateways at each home expose only the addresses belonging to the two common corners, even after forwarding. The other nine pages remain empty. A [control](test_architecture.py) that leaks the book to an unused port fails. [Replay](run.py) separately reproduces the archived bytes. From the repository root run

```sh
python -m model.archived_laws.return_vote.architecture
python -m pytest -q model/archived_laws/return_vote/test_architecture.py
```

The finite incidence and chain checks are executable mathematics with the argument above. The Lean structures state the interface. The identification of this particular federation with that interface is made here.
