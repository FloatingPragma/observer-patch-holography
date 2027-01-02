# Which agreed orders of events fit into one spacetime?

**2 January 2027 · Conditional theorem, standard mathematics.**

Several observers compare their books and agree on an order of events: which event could influence which. The order contains no durations and no distances. Is there a spacetime in which exactly these influences are possible? Yes, for every countable order in which only finitely many events lie between any two events. Does the order single out one spacetime as the description of these events? No. One fixed spacetime carries all these orders as parts. It can be chosen flat, in every dimension from 2+1 on. There is also one metric on $\mathbb R^4$ that carries all of them and satisfies the dominant and the strong energy condition. So the order alone does not select a geometry.

Some orders exclude some classes of spacetimes. Take five events without any relation among them, and for each two of the five one further event that follows exactly these two. These are 15 events with 20 relations. No globally hyperbolic spacetime of dimension 2+1 whose Cauchy surfaces are planes contains 15 events with exactly these relations. Flat spacetime of dimension 3+1 does. So does a flat spacetime of dimension 2+1 in which space has infinitely many handles.

The theorems concern the possible influences alone. They do not treat durations, clock readings or a uniform density of the events. The complete proofs are in [PROOFS.md](PROOFS.md).

**For the teams.** To draw an agreed order in a spacetime is no test of this spacetime, because the same order is also a part of the flat spacetime of Theorem 1 and of the curved spacetime of Theorem 2. A test of a geometry needs a reading that the order does not contain. By the theorems here an order alone can exclude the classes of spacetimes named in Theorem 1(ii) and Theorem 3.

## What the observers record and compare

**The order.** The observers agree on a set $P$ of events and on a relation $p\prec q$, which says that $p$ can influence $q$. It is transitive and irreflexive. Such a set is a *causal set* if for all $p,q$ the set of events $r$ with $p\prec r\prec q$ is finite. All causal sets in this note are countable, and they may be finite. We write $p\preceq q$ if $p\prec q$ or $p=q$. Two different events are *incomparable* if neither $p\prec q$ nor $q\prec p$. An order that is read from books contains the influences that left an entry. That it contains all causal relations among its events is then an additional premise.

**Spacetimes.** A *spacetime* is a connected, time-oriented, smooth Lorentzian manifold. We write $x\le y$ if $x=y$ or a future-directed causal curve runs from $x$ to $y$, and $x\ll y$ if a future-directed timelike curve does. A *Cauchy surface* is a subset that every inextendible timelike curve meets exactly once. It represents space at one time. A spacetime is *globally hyperbolic* if it has a Cauchy surface. Then all its Cauchy surfaces are homeomorphic.

**Embeddings.** An *embedding* of $P$ into a spacetime is an injective map $\iota$ such that $p\prec q$ holds exactly if $\iota(p)\le\iota(q)$, for all $p\ne q$. It is *strict* if in addition $p\prec q$ implies $\iota(p)\ll\iota(q)$. A strict embedding represents the order for both relations. Its image is *closed and discrete* if every compact part of the spacetime contains finitely many of the events. In causal set theory an embedding is called faithful if the events have in addition a uniform density with respect to the spacetime volume. We claim this property for no embedding in this note.

**Energy conditions.** The stress-energy tensor of a metric $g$ with cosmological constant $\Lambda$ is the one that Einstein's equation assigns to it,

```math
T_{ab}=\frac1{8\pi}\Bigl(R_{ab}-\frac12Rg_{ab}+\Lambda g_{ab}\Bigr).
```

No matter model is given. We take $\Lambda=0$ unless another value is mentioned. In dimension $n+1$ and with the Ricci tensor $\mathrm{Ric}(g)$ the conditions are as follows.

| Condition | Requirement |
|---|---|
| null | $\mathrm{Ric}(g)(k,k)\ge0$ for all null vectors $k$ |
| weak | the energy density $T_{ab}X^aX^b$ is nonnegative for all timelike $X$ |
| dominant | the vector $-g^{ac}T_{cb}X^b$ is causal and future-directed, or zero, for all future-directed timelike $X$ |
| strong | $T_{ab}X^aX^b\ge(n-1)^{-1}\tau g_{ab}X^aX^b$ for all timelike $X$, where $\tau=g^{ab}T_{ab}$. For $\Lambda=0$ this means $\mathrm{Ric}(g)(X,X)\ge0$ |

The dominant condition implies the weak one, and the weak one implies the null one.

**Orders of graphs.** For a finite graph $G$ without loops and multiple edges let $I(G)$ be the set of its vertices and edges with the order in which $v\prec e$ if $v$ is an endpoint of $e$, and in which no other pairs are comparable. This is the *incidence order* of $G$. The complete graph $K_5$ has five vertices and ten edges, and $I(K_5)$ is the order with 15 events from above.

**Surfaces.** A surface has *finite genus* if it is homeomorphic to an open subset of a closed surface, and *infinite genus* otherwise. Surfaces may be nonorientable.

## Worked example

Five events have the relations $a\prec c\prec d$, $b\prec d$ and $b\prec e$, and $a\prec d$ follows. Give each event a height: $0$ for $a$ and $b$, $1$ for $c$ and $e$, $2$ for $d$. Take as space the graph with the four edges $ac$, $cd$, $bd$, $be$, and let the length of an edge be the difference of the heights of its ends. So $bd$ has length $2$ and the other edges have length $1$. Put each event at its place in the graph, at the time $1.1$ times its height. Signals run along the edges with speed one.

| Pair | Distance in the graph | Time difference | Influence possible |
|---|---|---|---|
| $a,c$ and $c,d$ and $b,e$ | 1 | 1.1 | yes |
| $a,d$ and $b,d$ | 2 | 2.2 | yes |
| $b,c$ and $d,e$ | 3 | 1.1 | no |
| $a,b$ and $c,e$ | 4 | 0 | no |
| $a,e$ | 5 | 1.1 | no |

Exactly the agreed relations are possible. The reason is general. Consider a path in the graph, let $U$ be the length of its parts that run upwards and $W$ the length of the parts that run downwards. The heights of its ends differ by $U-W$, and its length is $U+W=\lvert U-W\rvert+2\min(U,W)$. Related events are joined by a path without downward parts, so their distance equals their difference in height. Every path between incomparable events has parts of both kinds and is longer than that. The excess is at least twice the length of the shortest edge, so for every finite order some factor slightly above one can take the place of $1.1$.

A graph is no manifold. The proofs replace it by a smooth surface with almost the same distances.

## Theorems

**Theorem 1.**

* (i) Let $n\ge2$, and let $C$ be the interior of the future light cone of the origin in Minkowski spacetime of dimension $n+1$. There is a discrete group $\Gamma$ of Lorentz transformations that acts freely and properly discontinuously on $C$, such that $C/\Gamma$ is a flat, globally hyperbolic spacetime into which every countable causal set has a strict embedding with closed and discrete image.
* (ii) Let $M$ be a flat, globally hyperbolic spacetime with simply connected Cauchy surfaces, and let $P$ be a causal set that has an embedding into $M$. If $P$ has a least or a greatest element, or if $M$ has a smooth spacelike Cauchy surface that is complete in the induced metric, then $P$ has an embedding into Minkowski spacetime of the same dimension.

Some finite causal sets have no embedding into Minkowski spacetime of any dimension ([Felsner, Fishburn and Trotter 1999](https://doi.org/10.1016/S0012-365X(98)00314-8)). Take one of them and add a least element if there is none. By (ii) the result has no embedding into any flat, globally hyperbolic spacetime with simply connected Cauchy surfaces.

**Theorem 2.** Let $n\ge3$. There is a complete Riemannian metric $h$ on $\mathbb R^n$ such that every countable causal set has a strict embedding with closed and discrete image into $\mathbb R^{n+1}$ with the metric $e^{2t}(-dt^2+h)$. This spacetime is globally hyperbolic and satisfies the dominant and the strong energy condition.

Conversely, let $A$ be a closed and discrete set of events in a globally hyperbolic spacetime. Then $A$ is countable, and the elements between $p,q\in A$ lie in the compact set of events $x$ with $p\le x\le q$, so there are finitely many of them. With Theorem 1 this shows that a countable partially ordered set is isomorphic to a closed discrete set of events in some globally hyperbolic spacetime if and only if it is a causal set.

**Theorem 3.**

* (i) Let $M$ be a globally hyperbolic spacetime of dimension 2+1 whose Cauchy surfaces are homeomorphic to an open subset of the sphere, for instance to the plane. If $I(G)$ has an embedding into $M$, then $G$ is planar.
* (ii) Let $M$ be a globally hyperbolic spacetime of dimension 2+1 whose Cauchy surfaces are homeomorphic to an open subset of a closed surface $\Sigma$, and let $\nu$ be the dimension of $H_1(\Sigma;\mathbb Z_2)$. Then the incidence order of $\nu+1$ disjoint copies of $K_5$, which has $15(\nu+1)$ elements, has no embedding into $M$. If $\Sigma$ is orientable, this already holds for $\frac12\nu+1$ copies.
* (iii) Every connected surface of infinite genus is a Cauchy surface of a flat, globally hyperbolic spacetime into which every countable causal set has a strict embedding with closed and discrete image.

So a connected surface is a Cauchy surface of some globally hyperbolic spacetime that admits all finite causal sets if and only if its genus is infinite, and then one flat spacetime can be chosen that admits all countable ones. For example, one sphere with $g$ handles has $\nu=2g$, and the order of $g+1$ copies of $K_5$ does not fit. In dimension 1+1, where the Cauchy surfaces are lines or circles, $I(K_4)$ with its ten events never has an embedding.

The spacetimes of Theorems 1(i) and 2 expand from a beginning at a finite time in the past. Static examples exist as well.

**Proposition 2.** For every $n\ge3$ there is a static, globally hyperbolic spacetime of dimension $n+1$ into which every countable causal set has a strict embedding with closed and discrete image. For $\Lambda=0$ it satisfies the strong energy condition and has negative energy density. For every sufficiently negative $\Lambda$ it satisfies the dominant energy condition.

For every $\Lambda < 0$ this spacetime violates the strong energy condition.

**Proposition 3.** Let $n\ge3$, let $V$ and $A$ be positive smooth functions on an open interval $J$, and let $F$ be a Riemannian manifold of dimension $n-1$ with constant curvature $-1$. If the metric $-V(y)^2dt^2+dy^2+A(y)^2h_F$, where $h_F$ is the metric of $F$, on $\mathbb R\times J\times F$ is globally hyperbolic, then it violates the weak energy condition for every $\Lambda\ge0$.

The metric of Proposition 2 has this form. Lemmas 1 to 6, Proposition 1 and Proposition 4 are in [PROOFS.md](PROOFS.md).

## How the proofs work

**From orders to one graph** ([proof](PROOFS.md#one-causal-set-that-contains-all-others)). There is one countable causal set that contains a copy of every other one. It is built by gluing finite orders. So it suffices to embed this single set. Its relations are drawn as a directed graph in which every vertex has two or three edges, and heights are chosen such that the edges become as long as we like.

**From the graph to a surface** ([proof](PROOFS.md#a-hyperbolic-surface)). On a surface of constant curvature $-1$ a closed geodesic of small length lies in the middle of a long thin tube. Each edge becomes such a tube, and each vertex a sphere with three holes that joins three tubes. The distances on the surface differ from those in the graph by errors whose sum over the whole infinite graph is finite. The times between related events are made larger by more than these errors. The incomparable events have a distance that exceeds their time difference by at least $6$.

**From the surface to spacetimes.** The cone over a complete hyperbolic manifold is flat ([proof of Theorem 1](PROOFS.md#flat-spacetimes)). For Theorem 2 the surface is placed into $\mathbb R^n$ and surrounded by a region in which curves are long ([proof](PROOFS.md#curved-spacetimes)). The expansion supplies enough positive energy to compensate the bounded negative curvature of space.

**Exclusion** ([proof](PROOFS.md#two-space-dimensions)). Project the causal curves between the events of $I(G)$ to a Cauchy surface. Two curves that belong to edges without a common endpoint cannot meet there, because a meeting point would give an influence that the order does not contain. This draws $G$ on the surface, and the theorem of Hanani and Tutte applies.

## What was known before

**Flat spacetime without identifications.** An embedding of a finite order into Minkowski spacetime of dimension $n+1$ is the same as a representation by balls in $\mathbb R^n$ ordered by inclusion. For every $n$ some finite orders have such a representation in a higher dimension and none in $\mathbb R^n$ ([Brightwell and Winkler 1989](https://doi.org/10.1007/BF00563524), [Meyer 1993](https://doi.org/10.1007/BF01110544)). [Fon-Der-Flaass (1993)](https://doi.org/10.1007/BF01111298) gave an infinite causal set without a representation in any dimension. [Felsner, Fishburn and Trotter (1999)](https://doi.org/10.1016/S0012-365X(98)00314-8) proved that there are finite ones, and [Meyer (2026)](https://arxiv.org/abs/2610.02329) gave the first explicit finite example, the 64 subsets of a set with six elements. [Scheinerman](https://doi.org/10.1137/0404040) proved that $I(G)$ embeds into Minkowski spacetime of dimension 2+1 exactly if $G$ is planar, and [later](https://doi.org/10.1002/jgt.3190170303) that it embeds into dimension 3+1 for every $G$.

**Curved spacetimes.** [Daughton (1998)](https://doi.org/10.1088/0264-9381/15/11/009) studied embeddings with a symmetry into spacetimes with spherical space. The full text of this paper was not available to us. [Paunković and Vojinović (2020)](https://doi.org/10.22331/q-2020-05-28-275) showed that the gates of every finite quantum circuit can be assigned to events of a globally hyperbolic spacetime such that $p\prec q$ implies the causal relation, and called the reverse implication an open question. [Gogioso, Stasinou and Coecke (2021)](https://doi.org/10.3389/fphy.2021.534265) describe a similar question as open.

**Tools.** That graphs can be approximated by surfaces is due to [Cassorla (1992)](https://doi.org/10.1512/iumj.1992.41.41029) and was made explicit by [Liu, Li and Li (2026)](https://arxiv.org/abs/2611.29469). With Lemma 1 this gives an embedding for each single finite order. Flat spacetimes of the form $C/\Gamma$ are classical: [Mess (2007)](https://doi.org/10.1007/s10711-007-9155-7), [Andersson and others (2007)](https://doi.org/10.1007/s10711-007-9164-6), [Bonsante (2005)](https://doi.org/10.4310/jdg/1122493997) and [Barbot (2005)](https://doi.org/10.1016/j.geomphys.2004.05.002). Barbot also proved the injectivity used in Theorem 1(ii) for a complete Cauchy surface. [Droste (2005)](https://doi.org/10.1063/1.2147607) constructed a universal causal set for the causal sets with finite pasts. [Schaefer and Štefankovič (2013)](https://doi.org/10.1007/978-3-319-03841-4_17) proved that the least genus, or Euler genus, of a surface on which a graph can be drawn with even numbers of crossings of independent edges adds up over the components of the graph. With Lemma 6 this also gives Theorem 3(ii). We found no earlier statement on one spacetime for all countable causal sets, on one flat spacetime for all of them, on the energy conditions or on the genus in dimension 2+1.

## What it adds to the public theorem

Theorem 4.2 of the synthesis paper [Observers are all you need](../../../../../paper/observers_are_all_you_need.tex), "Any order can be drawn", states that every finite strict partial order has a strict embedding, called faithful there, into a smooth, globally hyperbolic spacetime of 3+1 dimensions, with scalar curvature $-6$, $0$ or $6$ at the events as one likes. The spacetime there is built for the given order. Here one fixed spacetime serves for all countable orders together, it can be flat or satisfy the dominant energy condition, and Theorems 1(ii) and 3 name classes of spacetimes that some finite orders exclude.

## What it says about level-indexed repair

No measurement on the law enters this note. One statement uses the contact graph of its registers.

**The order on the law is a finite causal set.** Take the entries in the books of a finite settled run of the [reference law](../../SPEC.md) as events. Each register keeps one book. Each entry follows the preceding entry in the same book, and each receipt follows the issue of the same payment ([the causal order on the law](../../DETAILS.md#three-different-orderings)). Each of these relations points from an earlier step of the run to a later one. So there are no cycles, and the transitive closure is an order on finitely many events, a finite causal set. It is the order of recorded influence. With the same opening, links, first lane, receiver priorities and interventions it is [the same for every permissible order of independent senders and receivers](../../LOCAL_HISTORY.md). The delivery of a page can be added as an event. It follows the sealing of this page and the contact that carries it, and it precedes the next entry of the receiving book. The same reason shows that the result is a finite causal set.

**What applies to it.** Theorems 1(i), 2 and 3(iii) and Proposition 2 apply to this order without any further premise. The order of payments and pages of every finite run has a strict embedding into the flat spacetime $C/\Gamma$ of each dimension from 2+1 on, and into the curved spacetime of Theorem 2. The entries of one book are a chain. In each of these reconstructions successive entries are joined by timelike curves, so each book lies on a timelike curve with finitely many corners. This is a property of the construction. The places and times in these embeddings also come from it. No observer has measured them, and the same order has embeddings into spacetimes with different dimension and curvature.

**What the order of a run could exclude.** Assume that the recorded relations are exactly the causal relations among the entries. This is an additional premise, because a withheld payment can influence a later entry and leaves none itself. If 15 entries then have exactly the relations of $I(K_5)$, Theorem 3(i) excludes every reconstruction by a globally hyperbolic spacetime of dimension 2+1 whose Cauchy surfaces are planes or spheres. This holds for every choice of clocks and densities. A group of observers that knows only a part of the order can miss a relation, and a missing comparison is no proof that no influence was possible.

**What the contact graph decides beforehand.** Recorded influence moves along contacts between registers. On the bounded Level 202 patch the contact graph of the registers is planar, and the argument of Lemma 6 shows that $I(K_5)$ cannot occur. Its absence there says nothing about a dimension of spacetime. On a complete sphere of any level the contact graph lies on a closed surface of genus five, and the incidence order of six disjoint copies of $K_5$ cannot occur. Both statements follow from [Proposition 4](PROOFS.md#books-on-a-contact-graph).

**What is needed before a geometry can be called measured.** The order leaves all durations and distances free. At least two kinds of readings have to be added.

* *Clocks.* The elapsed time between two entries of one book on a named observer's clock, with a tested calibration. A book counts receipts, and the [conversion of this count to proper time is open](../../DETAILS.md#three-different-orderings).
* *Ranges.* The time between the dispatch of a signal to a named home and its return, on the same clock, with a stated premise on the speed of the signal and on the delay at the other home.

A count of events can replace a volume only under a premise on their density. The note [Can the recorded order supply a time scale?](../community/ORDER.md) tests independent uniform sampling on complete spheres of the law at two levels for two static models of space, and finds that no duration makes both of its counts typical.

## What is open

1. Does every finite causal set have an embedding into a static, globally hyperbolic spacetime of dimension 3+1 that satisfies the dominant energy condition with $\Lambda=0$? Proposition 3 excludes the simplest form of the metric. For a metric $-dt^2+h$ this asks, for each finite causal set, for a complete manifold of dimension three with nonnegative Ricci curvature whose distances realize it. Such manifolds cannot approximate arbitrarily well the distances in a graph in which three edges meet, since their limits have no branching geodesics ([Deng 2025](https://doi.org/10.2140/gt.2025.29.1037)). The excess estimate of [Abresch and Gromoll (1990)](https://doi.org/10.1090/S0894-0347-1990-1030656-6) makes this quantitative.
2. Does Theorem 1(ii) hold without the assumption on $P$ or $M$ in its second sentence?
3. Which causal sets have embeddings with uniform density? The theorems here do not help with this question, because their embeddings ignore the density.
4. Does $I(K_5)$ occur in the recorded order of a run of level-indexed repair on a complete sphere?

## Check

Run `python3 -IBS check.py`. The [program](check.py) decides in exact arithmetic all 105 pairs of the 15 events of $I(K_5)$ on the hyperbolic surface. It does so by the bounds of Lemma 4 and Proposition 1 and computes no distances on the surface independently. It also tests the worked example, random orders, the gluing of orders, the bounds on distances, the crossings of $K_5$ in the plane, the curvature formulas and the contact graphs of the law. The patch needs the file of the Level 202 opening in the folder of the law, and the program says so if the file is missing. Three controls must fail: the times $s_p$ without the correction, the upper bound of Lemma 4 with $\ell_3/100$ in place of $\ell_3$, and the cosmological constant $\Lambda=-5$ for $n=3$. The program does not test Theorem 1(ii), Lemma 5, the infinite part of the constructions or the topology in Theorem 3.

The proofs were checked by independent readings with AI tools. Review by people is still to come.
