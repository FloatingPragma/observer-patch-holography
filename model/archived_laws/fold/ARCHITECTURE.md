# The finite A1 architecture of Fold

[Law](README.md) · [Three premises](../../../docs/BASIS.md#the-three-premises) · [Requirements](../../candidate_laws/REQUIREMENTS.md) · [Checker](architecture.py) · [Controls](test_architecture.py)

**A1 holds on the specified 20-home and 80-home apparatus and their refinement.** Take the cell, actuator, detector and service protocol as builder choices. The checks below identify their interfaces, the common record at each overlap and the oriented spherical support. This is a finite construction. Selecting an architecture from other possibilities, extending it through level 202 and identifying the final OPH law remain separate questions.

## What a home reads

The [carrier](../../executable_model/carrier.py) numbers local port $i$ of home $h$ by $12h+i$. Each home retains the 30 internal seams of the [oriented cell](frames.py) with its 20 faces. The [boundary test](lean/test_cell.py) checks the port relabeling against [CoreAxioms](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L104-L126). Three distinct ports also have external seams. A seam between homes $g,h$ specifies both local gateway numbers. It corresponds to a common triangle side with endpoints $a,b$. The two directed contacts have opposite authorship, one at each endpoint. [Issuing the addresses](law.py) preserves an inherited key even when the far end of its side becomes a midpoint.

Two integer arrays specify the complete real twelve-dimensional command. [Response, turns and probes](PROBES.md) proves faithfulness, skew adjointness, all ordered brackets and the action of the proper turns. Fold sends either sign on common axis 0. Test the actuator separately from the line contest. The [cell certificate](lean/Cell.lean) instantiates the boundary. [Python tests](lean/test_cell.py) bind its literals to the installed numbering.

Take the [carrier's operational fields](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L117-L126) to be its control, retained directions or comparison table, incoming packets, proposal stream, stage and journal. Fixing the schedules and streams determines each instruction. Compare two line offers. Both authors issue the chosen sign to their marked instruments. Rechart the two measured pairs and reject disagreement. A blank adds nothing. Each committed pair circulates around the corner before export to quiescence. Independent preparations and the sequence of questions are supplied.

A home counts one settled pulse as one local addition. Each entry contains the address and both author words. The controller registers the setting separately. The [journal and checkpoint](architecture.py) retain repeated uses of a seam under distinct local addition numbers. Each checkpoint exposes exactly the first n entries. A service wave is an arrival index inside one pulse. It gives no elapsed time. Gateway readback keeps the numbered entries for either endpoint of the common side. The other nine ports have empty exchange pages and retain their actuator response.

## The source of the overlap nerve

The overlap is the support of available local comparisons. Activate all directed addresses of the atlas to test it. Each corner has five or six incident homes. From the two authors of any address, two nearest-neighbour exchanges along its ring reach exactly those homes. [The wiring control](test_architecture.py) checks this for every address, then checks complete export. In an actual Fold trial only one address fires per pulse. Taking the nerve of a single sparse pulse would lose most of the screen. Taking the nerve of the final replicated books would make all homes overlap.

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

## A2 and the measured comparison

At each registered setting the line contest is keyed by seed, source address and question index. The same settings, answers so far and coupled streams give the same next signed command. The measured word becomes identical after recharting by the calibrated permutation identity. The local table or the relay then performs the same update. Induction on the finite programme gives the same common words in both refinements. The clocks count additions locally. Transmission waves can differ. A change of local labels also transports the chosen marked chart. Drawing a new mark would change the preparation.

[Results](records/results.json) include 60 inherited addresses and 120 failures of the naive parent map, 720 and 4,320 ordered triple checks, and 136 five-sign releases per screen. The [checkpoint tests](test_architecture.py) examine all twelve port pages at every prefix including the empty one. A switched gateway, a missing internal edge and an inconsistent pair of words are separate controls. Run the [package tests](README.md#reproduce) from the repository root.

The proof above is finite mathematics with executable incidence checks. The Lean boundary certificate leaves the federation and the passage from Python code to a carrier to these separate arguments. A1 here covers the stated apparatus on 20 and 80 homes. The count at level 202 and correspondence to the physical universe require separate evidence.
