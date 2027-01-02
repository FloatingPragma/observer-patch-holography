# Proofs for "Which agreed orders of events fit into one spacetime?"

This file contains the complete proofs of the theorems and propositions in the [README](README.md). The definitions are given there.

Contents: [Product spacetimes](#product-spacetimes) · [Heights](#heights) · [One causal set that contains all others](#one-causal-set-that-contains-all-others) · [A hyperbolic surface](#a-hyperbolic-surface) · [Flat spacetimes](#flat-spacetimes) · [Curved spacetimes](#curved-spacetimes) · [Static spacetimes](#static-spacetimes) · [Two space dimensions](#two-space-dimensions) · [Books on a contact graph](#books-on-a-contact-graph) · [One copy at Level 0](#one-copy-at-level-0)

**Notation.** The letter $d$ with a metric as index is the distance of this Riemannian metric, and $\mathrm{Ric}(g)$ is the Ricci tensor of the metric $g$. Curvature $-1$ means constant curvature $-1$. The hyperbolic space of dimension $n$ is $H^n$. A group acts *properly discontinuously* on a manifold if every compact set meets only finitely many of its images. If the action is also free, the quotient is a manifold.

## Product spacetimes

**Lemma 1.** Let $(S,h)$ be a complete connected Riemannian manifold of dimension $n\ge2$, let $\lambda\ge0$, and let $g=e^{2\lambda t}(-dt^2+h)$ on $\mathbb R\times S$.

* (i) $(t,x)\le(t',x')$ holds if and only if $t'-t\ge d_h(x,x')$, and $(t,x)\ll(t',x')$ if and only if $t'-t > d_h(x,x')$.
* (ii) $g$ is globally hyperbolic.
* (iii) For $g$ with $\Lambda=0$ the null, the strong and the dominant energy condition are equivalent. They hold if and only if $\mathrm{Ric}(h)\ge-(n-1)\lambda^2h$.

*Proof.* Causal relations and Cauchy surfaces do not change if the metric is multiplied by a positive function, so we may take $\lambda=0$ in (i) and (ii). A causal curve can be parametrized by $t$. Its projection to $S$ then has speed at most one, and speed less than one if the curve is timelike. This gives one direction of (i). The other direction follows by running through a shortest curve of $(S,h)$, which exists by completeness, with constant speed. For (ii), suppose that $t$ is bounded above along a future-inextendible causal curve. Then the projection of the curve has finite length and converges by completeness, so the curve has a future endpoint, a contradiction. The same holds for the past. Hence every inextendible causal curve meets each surface of constant $t$, and exactly once because $t$ increases along it. These surfaces are Cauchy surfaces.

For (iii) let first $\lambda > 0$. In terms of $T=e^{\lambda t}/\lambda$ the metric is $-dT^2+\lambda^2T^2h$. For a metric $-dT^2+a(T)^2h$ the Ricci tensor is $-n(a''/a)dT^2+\mathrm{Ric}(h)+(aa''+(n-1)a'^2)h$. With $a=\lambda T$ we obtain the *Ricci identity*

```math
\mathrm{Ric}(g)=\mathrm{Ric}(h)+(n-1)\lambda^2h ,
```

and this tensor vanishes on the direction of $T$. The identity also holds for $\lambda=0$ with $T=t$. Every vector $v$ tangent to $S$ has a multiple of the direction of $T$ such that the sum is null, so the null energy condition is equivalent to $\mathrm{Ric}(g)(v,v)\ge0$ for all such $v$, which is the stated inequality. The strong and the dominant energy condition imply the null energy condition. Conversely, let the inequality hold. Then $\mathrm{Ric}(g)(X,X)\ge0$ for all vectors $X$, which includes the strong energy condition. Choose an orthonormal frame that contains the direction of $T$ and in which $\mathrm{Ric}(g)$ is diagonal, with entries $0$ and $r_1,\dots,r_n\ge0$. The scalar curvature is $R=r_1+\dots+r_n$. So the energy density is $R/16\pi$, and the principal pressures are $(r_i-\frac12R)/8\pi$. Since $0\le r_i\le R$, their absolute values are at most the energy density. This is the dominant energy condition. $\square$

## Heights

A *directed graph* $D$ consists of a countable set of vertices and a set of edges, each of which runs from one vertex to another. We write $u\to v$ if $u\ne v$ and some path that follows the directions of the edges runs from $u$ to $v$. We say that $q$ *covers* $p$ in a causal set if $p\prec q$ and no element lies between them. The *covering graph* has an edge from $p$ to $q$ for each such pair. Because intervals are finite, $p\prec q$ holds exactly if $p\to q$ in this graph.

**Lemma 2.** Let $D$ be a directed graph in which any two vertices are joined by finitely many directed paths, and in which no directed path returns to its starting point. Let a number $c(e) > 0$ be given for every edge $e$. Then there is a real function $s$ on the vertices such that $s(v)-s(u)\ge c(e)$ for every edge $e$ from $u$ to $v$.

*Proof.* For $u\to v$ let $m(u,v)$ be the largest sum of the numbers $c(e)$ along a directed path from $u$ to $v$. Then $m(u,w)\ge m(u,v)+m(v,w)$ if $u\to v\to w$. Enumerate the vertices as $v_1,v_2,\dots$ and choose the values $s(v_1),s(v_2),\dots$ one after the other such that $s(v_j)-s(v_i)\ge m(v_i,v_j)$ whenever $v_i\to v_j$. At step $k$ the value $s(v_k)$ has to be at least $s(v_i)+m(v_i,v_k)$ for all $i < k$ with $v_i\to v_k$, and at most $s(v_j)-m(v_k,v_j)$ for all $j < k$ with $v_k\to v_j$. These are finitely many conditions. No lower bound exceeds an upper bound, because $s(v_j)-s(v_i)\ge m(v_i,v_j)\ge m(v_i,v_k)+m(v_k,v_j)$ by the earlier choices. $\square$

We call $s$ a *height function* and give the edge $e$ from $u$ to $v$ the length $L_e=s(v)-s(u)$. Let $D$ be connected and let these lengths have a positive lower bound, as in the construction below. With these lengths $D$ becomes a metric space $X$, in which the distance of two points is the infimum of the lengths of paths, which may use edges against their direction. The function $s$ extends linearly to the edges. Consider a path in $X$ from $x$ to $y$, let $U$ be the length of the parts that run in the direction of the edges, and $W$ the length of the other parts. Then $s(y)-s(x)=U-W$, and we have the *detour identity*

```math
\text{length of the path}\ =\ U+W\ =\ \lvert s(y)-s(x)\rvert+2\min(U,W) .
```

Along a directed path the distance equals the difference of the heights. If two points are not joined by a directed path, their distance is larger.

## One causal set that contains all others

We call a subset $X$ of an ordered set *convex* if it contains every element that lies between two elements of $X$.

**Lemma 3.** There is a countable causal set $\mathcal U$ such that every countable causal set is isomorphic to a convex subset of $\mathcal U$.

*Proof.* We first describe how to glue two ordered sets $X$ and $Y$ along $Z=X\cap Y$. Suppose that the two orders agree on $Z$ and that $Z$ is convex in $X$ and in $Y$. For $x\in X\setminus Z$ and $y\in Y\setminus Z$ let $x\prec y$ if $x\prec z\prec y$ for some $z\in Z$, and $y\prec x$ if $y\prec z\prec x$ for some $z\in Z$. If $x,x'\in X$ and $y\in Y\setminus Z$ satisfied $x\prec y\prec x'$, there would be $z,z'\in Z$ with $x\preceq z\prec y\prec z'\preceq x'$, and $y$ would lie in $Z$ by convexity. So no element of $Y\setminus Z$ lies between elements of $X$, and the same holds with $X$ and $Y$ exchanged. Transitivity only has to be checked in the remaining cases, where it follows from the definition. So $X\cup Y$ is an ordered set that induces the given orders on $X$ and $Y$, and both are convex in it.

Consider finite sequences $\sigma=(C_1,\dots,C_m)$ in which $C_i$ is an order on a set $\lbrace1,\dots,k_i\rbrace$ with $k_1 < \dots < k_m$, and each $C_i$ is a convex subset of $C_{i+1}$ with the induced order. There are countably many such sequences. Enumerate them such that every sequence comes after its proper initial segments. We construct finite ordered sets $U_0\subset U_1\subset\cdots$ with $U_0$ empty, each convex in the next one. Let $\sigma=(C_1,\dots,C_m)$ be the sequence number $j$. By construction $U_{j-1}$ contains a convex copy of $C_{m-1}$, which was added for the sequence $(C_1,\dots,C_{m-1})$. Glue $C_m$ to $U_{j-1}$ along this copy, and call the result $U_j$. For $m=1$ add a disjoint copy of $C_1$. Let $\mathcal U$ be the union of all $U_j$. Each $U_j$ is finite and convex in $\mathcal U$, so all intervals of $\mathcal U$ are finite.

Let $P$ be a countable causal set. The convex hull of a finite subset of $P$ is a union of finitely many intervals and hence finite. So $P$ is the union of an increasing sequence of finite convex subsets, or is itself finite. Label the elements of $P$ by $1,2,\dots$ such that these subsets become initial segments. The sequence of subsets, cut off at any length $m$, is one of the sequences $\sigma$. The copies for growing $m$ extend one another, and their union is a convex copy of $P$ in $\mathcal U$. $\square$

## A hyperbolic surface

We construct a surface whose distances are almost those of a graph.

**The graph.** First we enlarge $\mathcal U$ so that its covering graph is connected. Let $p_1,p_2,\dots$ be the elements of $\mathcal U$. For each $i$ add a new element $z_i$ and let $x\prec z_i$ if $x\preceq p_i$ or $x\preceq p_{i+1}$. No element lies above $z_i$. The result is a countable causal set $\mathcal P$, and the order of $\mathcal U$ has not changed.

Let $D$ be the directed graph whose vertices are the pairs $(p,j)$ with $p\in\mathcal P$ and an integer $j\ne0$. The vertices with the same $p$ form a *column*, in which an edge runs from each vertex to the next higher one. So the edge that starts at $(p,-1)$ ends at $(p,1)$. We denote it by $e_p$. Number the pairs $(p,q)$ such that $q$ covers $p$ by the even numbers $m=2,4,\dots$, and draw for the pair with the number $m$ an edge from $(p,m)$ to $(q,-m)$. Every vertex has two or three edges, and $D$ is connected. A directed path that leaves a column passes through the columns of a chain of covering relations and is determined by this chain and its endpoints. Hence $D$ satisfies the assumptions of Lemma 2. For $p\ne q$ we have the *reachability rule*

```math
(p,1)\to(q,-1)\quad\text{if and only if}\quad p\prec q .
```

Indeed, if $p\prec q$, a path moves up from $(p,1)$ to the first covering relation of a chain from $p$ to $q$, arrives in the next column at a negative level, and continues in the same way.

**Pairs of pants.** Near a closed geodesic of length $\ell$ on a surface of curvature $-1$ the metric is $dr^2+\cosh^2r\ d\theta^2$, where $\theta$ has the period $\ell$ and $r$ is the distance from the geodesic. The circle at the distance $r$ has the length $\ell\cosh r$ and stays shorter than one up to $r\approx\log(2/\ell)$. So a short closed geodesic lies in the middle of a long thin tube, and $\ell$ controls the length of the tube although the curvature is fixed. By the collar theorem tubes of this kind exist around all short closed geodesics and are disjoint ([Buser 1978](https://doi.org/10.1007/BF01168048)).

A *pair of pants* is a compact surface of curvature $-1$ that is homeomorphic to a sphere with three holes and bounded by three closed geodesics. The lengths $\ell_1,\ell_2,\ell_3 > 0$ of these geodesics can be prescribed ([Buser 2010](https://doi.org/10.1007/978-0-8176-4992-0)). The pair of pants consists of two congruent hexagons with right angles. The reflection that exchanges the hexagons maps the pair of pants onto one of them without increasing lengths, so the distance $\delta$ of the first two geodesics is the length of a side of the hexagon. Hyperbolic trigonometry gives the *hexagon formula* ([Choi, Rafi and Series 2008](https://doi.org/10.1007/s00039-008-0675-6))

```math
\cosh\delta=\frac{\cosh\frac{\ell_3}2+\cosh\frac{\ell_1}2\cosh\frac{\ell_2}2}{\sinh\frac{\ell_1}2\sinh\frac{\ell_2}2} .
```

**Lemma 4.** Let $b(\ell)=\log\coth(\ell/4)$. Then $b(\ell_1)+b(\ell_2)\le\delta$, and $\delta\le b(\ell_1)+b(\ell_2)+\ell_3$ if $\ell_3\le2$.

*Proof.* For $b_i=b(\ell_i)$ we have $\cosh b_i=\coth(\ell_i/2)$ and $\sinh b_i=1/\sinh(\ell_i/2)$. By the addition theorems $\cosh(b_1+b_2)$ is the right side of the hexagon formula with $\cosh\frac{\ell_3}2$ replaced by one, and

```math
\sinh(b_1+b_2)=\frac{\cosh\frac{\ell_1}2+\cosh\frac{\ell_2}2}{\sinh\frac{\ell_1}2\sinh\frac{\ell_2}2} .
```

The first inequality follows. Since $\cosh$ is convex, $\cosh\delta\ge\cosh(b_1+b_2)+(\delta-b_1-b_2)\sinh(b_1+b_2)$. Hence

```math
\delta-b_1-b_2\ \le\ \frac{\cosh\frac{\ell_3}2-1}{\cosh\frac{\ell_1}2+\cosh\frac{\ell_2}2}\ \le\ \tfrac12\bigl(\cosh\tfrac{\ell_3}2-1\bigr)\ \le\ \ell_3 .
```

$\square$

The number $b(\ell)$ is the width of the tube in the collar theorem, and the first inequality is a form of this theorem. By the lemma a pair of pants with short boundary geodesics looks like a vertex with three edges, whose lengths inside the pair of pants are $b(\ell_1)$, $b(\ell_2)$ and $b(\ell_3)$. That hyperbolic surfaces with short closed geodesics resemble graphs is well known ([Anderson, Parlier and Pettet 2016](https://doi.org/10.1353/ajm.2016.0010)). Here the sum of all errors is made finite for an infinite graph.

**The surface.** Enumerate the edges of $D$ as $e_1,e_2,\dots$. By Lemma 2 there is a height function $s$ such that $L_e\ge2^{i+4}$ for $e=e_i$. Define $\ell_e$ by $\tanh(\ell_e/4)=e^{-L_e/2}$. This is the *choice of lengths*, and it gives

```math
b(\ell_e)=\tfrac12L_e\ge2^{i+3}\quad\text{and}\quad\ell_e\le2^{-i-3}\qquad\text{for }e=e_i .
```

For every vertex $v$ take a pair of pants $Y_v$ two or three of whose boundary geodesics belong to the edges $e$ at $v$ and have the lengths $\ell_e$. If $v$ has only two edges, there is a third boundary geodesic $c_v$. We choose its length $\ell(c_v)$ so small that $b(\ell(c_v))\ge\lvert s(v)\rvert+4$, and that $\ell(c_v)\le2^{-i-3}$ for the edges $e_i$ at $v$. For every edge $e$ glue the two boundary geodesics that belong to it, and denote the resulting closed geodesic by $\gamma_e$. All these gluings shall respect the orientations. The result is an oriented surface $S_0$ with the boundary curves $c_v$.

Let $Q$ be a surface of curvature $-1$ whose boundary consists of closed geodesics of the lengths $\ell(c_v)$, one for each vertex $v$ with two edges, such that every component of $Q$ has a boundary curve, and glue $Q$ to $S_0$ along these curves. We require that $Q$ consists of funnels and of pairs of pants with boundary geodesics of length at most one. A *funnel* is a half-infinite tube that widens exponentially, the product of $[0,\infty)$ and a circle with the metric $dr^2+\cosh^2r\ d\theta^2$. The simplest choice is one funnel for every $c_v$. We take it except in the proof of Theorem 3(iii). Since all curves used for gluing are geodesics, we obtain a connected smooth surface $S=S_0\cup Q$ without boundary, with a metric $h'$ of curvature $-1$. We write $d'$ for its distance.

**The events.** Choose a point $x_p$ on the geodesic $\gamma_e$ with $e=e_p$ for every $p\in\mathcal P$, and let $s_p$ be the mean of $s$ at the two ends of $e_p$. Let $\varepsilon_v$ be the sum of the numbers $2^{-i-1}$ over the edges $e_i$ at $v$. The margin in these numbers is used in the proof of Proposition 2. The *choice of times* is

```math
t_p=s_p+2\sum_v\varepsilon_v ,
```

where the sum runs over the vertices $v$ with $v=(p,-1)$ or $v\to(p,-1)$. Every edge has two ends, so the sum of all $\varepsilon_v$ is at most one, and $0\le t_p-s_p\le2$.

**Proposition 1.** The surface $(S,h')$ is complete, and the set of all $x_p$ with $p\in\mathcal P$ is closed and discrete in $S$. If $p\prec q$, then $d'(x_p,x_q) < t_q-t_p$. If $p$ and $q$ are incomparable, then $d'(x_p,x_q) > \lvert t_q-t_p\rvert$.

*Proof.* All boundary geodesics of the pairs of pants in $S$ have length at most one. By Lemma 4 a curve that crosses a pair of pants from one boundary geodesic to another has length at least $2b(1) > 2$. Hence a bounded subset of $S$ meets finitely many pairs of pants and funnels. So closed bounded subsets are compact, which implies completeness, and they contain finitely many points $x_p$.

*Related events.* Let $p\prec q$. By the reachability rule there is a directed path with edges $f_0=e_p,f_1,\dots,f_k=e_q$ that passes through the vertices $v_1=(p,1),\dots,v_k=(q,-1)$. Follow in the pair of pants of each $v_i$ a shortest curve between the geodesics of $f_{i-1}$ and $f_i$, and connect these curves and the points $x_p,x_q$ along the geodesics of the edges $f_i$. On the geodesic of an edge $f$ this costs at most $\frac12\ell_f$. By Lemma 4 the curve at $v_i$ has length at most half the sum of the lengths $L$ of $f_{i-1}$ and $f_i$ plus the length of the third boundary geodesic. The sum of the terms with $L$ is the length of the directed path from the midpoint of $e_p$ to the midpoint of $e_q$, which is $s_q-s_p$. By the choice of the lengths the other terms add up to less than the sum $E$ of $\varepsilon_v$ over $v=v_1,\dots,v_k$. In the choice of times the vertices $v_i$ contribute to $t_q$ and not to $t_p$, and every vertex that contributes to $t_p$ contributes to $t_q$. Therefore $d'(x_p,x_q) < s_q-s_p+E < t_q-t_p$.

*Incomparable events.* Let $p$ and $q$ be incomparable, and consider a curve from $x_p$ to $x_q$ that stays in $S_0$. Let $f_0=e_p,f_1,\dots,f_k=e_q$ be the edges whose geodesics it meets one after the other, where we list an edge only if it differs from the previous one. Between the geodesics of $f_{i-1}$ and $f_i$ the curve runs in one pair of pants. By Lemma 4 it has there at least the length $\frac12L+\frac12L'$, where $L$ and $L'$ are the lengths of the two edges. The sum over $i$ is the length of a path in $X$ from the midpoint of $e_p$ to the midpoint of $e_q$. By the reachability rule this path is not directed in either direction, so it contains at least one half edge in each direction. Half edges have length at least $16$. By the detour identity the length of the path is at least $\lvert s_q-s_p\rvert+32$.

Now let the curve leave $S_0$, for the first time through $c_v$ and for the last time back through $c_w$. By the same argument its part from $x_p$ to $c_v$ has at least the length of a path in $X$ from the midpoint of $e_p$ to $v$, plus $b(\ell(c_v))$. This is at least $\lvert s(v)-s_p\rvert+\lvert s(v)\rvert+4\ge\lvert s_p\rvert+4$. In the same way the last part, from $c_w$ to $x_q$, has length at least $\lvert s_q\rvert+4$. So in both cases the curve has length at least $\lvert s_q-s_p\rvert+8 > \lvert t_q-t_p\rvert$. $\square$

## Flat spacetimes

**Proof of Theorem 1(i).** The points $X$ with $\eta(X,X)=-1$ in $C$, where $\eta$ is the Minkowski metric, form the hyperbolic space $H^n$. In terms of $T=(-\eta(X,X))^{1/2}$ and $X/T\in H^n$ the cone $C$ is the product $(0,\infty)\times H^n$ with the metric $-dT^2+T^2k$, where $k$ is the metric of $H^n$. Every complete surface of curvature $-1$ is a quotient of $H^2$ by isometries. So $S=H^2/\Gamma$ with a discrete group $\Gamma$ of Lorentz transformations in dimension 2+1 that acts freely and properly discontinuously on $H^2$. Let $\Gamma$ act on Minkowski spacetime of dimension $n+1$ by leaving the remaining $n-2$ coordinates unchanged. The projection from $H^n$ to $H^2\subset H^n$ that maps each point to the closest point of $H^2$ does not increase lengths and commutes with $\Gamma$. Hence $\Gamma$ acts freely and properly discontinuously on $H^n$ and on $C$, the surface $S$ is a closed subset of the complete manifold $H^n/\Gamma$, and the distance of two points of $S$ in $H^n/\Gamma$ is their distance in $S$.

The quotient $C/\Gamma$ is $(0,\infty)\times H^n/\Gamma$ with the metric $-dT^2+T^2\bar k$, where $\bar k$ is the metric of $H^n/\Gamma$. For $T=e^t$ this is $e^{2t}(-dt^2+\bar k)$. By Lemma 1 it is globally hyperbolic, and by Proposition 1 the map $p\mapsto(t_p,x_p)$ is a strict embedding of $\mathcal P$. Its image is closed and discrete, because a compact set contains events over finitely many points $x_p$. These properties hold for every subset of $\mathcal P$, and by Lemma 3 every countable causal set is isomorphic to a subset of $\mathcal U\subset\mathcal P$. $\square$

**Proof of Theorem 1(ii).** A globally hyperbolic spacetime is homeomorphic to the product of $\mathbb R$ and a Cauchy surface ([Bernal and Sánchez 2005](https://doi.org/10.1007/s00220-005-1346-1)). So $M$ is simply connected, and since it is flat, there is a local isometry $\Phi$ from $M$ to Minkowski spacetime that respects the time orientations. It maps causal curves to causal curves, so $X\le Y$ implies $\Phi(X)\le\Phi(Y)$.

*Complete Cauchy surface.* Let $E$ be a smooth spacelike Cauchy surface that is complete in the induced metric. [Barbot (2005)](https://doi.org/10.1016/j.geomphys.2004.05.002) proved that $\Phi$ is then injective. We repeat the short argument, because it also shows that $\Phi$ respects the order in both directions. The projection of $\Phi(E)$ to $\mathbb R^n$ along the time axis defines a map from $E$ to $\mathbb R^n$ that is a local diffeomorphism and does not decrease lengths. Since $E$ is complete, this map is a covering, and it is bijective because $\mathbb R^n$ is simply connected. Hence $\Phi$ is injective on $E$, and $\Phi(E)$ is the graph of a function on $\mathbb R^n$ whose gradient is smaller than one. A straight line with timelike or null direction meets such a graph at most once.

Let $X,Y\in M$ with $\Phi(X)\le\Phi(Y)$, and let $l$ be a straight line with timelike or null direction through $\Phi(X)$ and $\Phi(Y)$. Consider the maximal geodesics of $M$ through $X$ and through $Y$ that $\Phi$ maps into $l$. Each of them is an inextendible causal curve and meets $E$. Both meet $E$ at the same event, because $\Phi$ is injective on $E$ and $l$ meets $\Phi(E)$ only once. They have the same direction there, so they coincide. Hence $X$ and $Y$ lie on one causal geodesic, along which $\Phi$ is injective and preserves the order, and $X\le Y$. In particular $X=Y$ if $\Phi(X)=\Phi(Y)$. So $\Phi$ maps the events of $P$ to an embedding.

*Least element.* Let $A$ be the event of the least element, and let $J$ be the set of events $X\ge A$. In a globally hyperbolic spacetime every $X\in J$ lies on a causal geodesic from $A$. The map $\Phi$ takes these geodesics to straight lines from $\Phi(A)$, and $\Phi(X)$ determines the initial vector of the line and hence $X$. So $\Phi$ is injective on $J$.

We show that $\Phi(X)\le\Phi(Y)$ implies $X\le Y$ for $X,Y\in J$. Let $c_0$ be the straight line from $\Phi(A)$ to $\Phi(Y)$, and $c_1$ the broken line from $\Phi(A)$ over $\Phi(X)$ to $\Phi(Y)$, both parametrized by the time coordinate. The curves $c_\sigma=(1-\sigma)c_0+\sigma c_1$ are causal. Consider the set of all $\sigma\in[0,1]$ for which $c_\sigma$ lifts to a curve in $M$ from $A$ to $Y$. It contains $0$, and it is open because $\Phi$ is a local diffeomorphism. All these lifts run in the set of events between $A$ and $Y$. By global hyperbolicity this set is compact, so there are neighbourhoods of uniform size that $\Phi$ maps diffeomorphically, and the set of all $\sigma$ is closed. So $c_1$ has a lift. It passes through an event $X'\in J$ with $\Phi(X')=\Phi(X)$, and $X'=X$ because $\Phi$ is injective on $J$. Hence $X\le Y$, and $\Phi$ maps the events of $P$ to an embedding. For a greatest element reverse the direction of time. $\square$

## Curved spacetimes

We now place $S$ into $\mathbb R^n$ and surround it by a region in which curves are long. Every conformal class on a manifold contains a complete metric of bounded curvature ([Müller and Nardmann 2015](https://doi.org/10.1007/s00208-014-1162-z)). In the next lemma the distances on $S$ stay unchanged as well.

**Lemma 5.** Let $n\ge3$, and let $S\subset\mathbb R^3\subset\mathbb R^n$ be a closed connected subset that is a smooth surface, with a complete metric $h'$ of curvature $-1$. There is a complete metric $h$ on $\mathbb R^n$ with bounded Ricci curvature such that $d_h(x,y)=d'(x,y)$ for all $x,y\in S$, where $d'$ is the distance of $(S,h')$.

*Proof.* *The function u.* Let $\varrho$ be the distance from a fixed point in $(S,h')$, and let $\tilde\varrho$ be its lift to the universal covering $H^2$. Let $w$ be the average of $\tilde\varrho$ with a smooth nonnegative weight that depends only on the distance, has total mass one and vanishes at distances larger than one. Since $\tilde\varrho$ changes at most by the distance and $H^2$ is homogeneous, $\lvert w-\tilde\varrho\rvert\le1$, and the first and second derivatives of $w$ are bounded. The function is invariant under the covering group and defines a function $u_0$ on $S$. Put $u=3(u_0+2)\ge3(1+\varrho)$.

*A neighbourhood of S.* A surface that is a closed subset of $\mathbb R^3$ is orientable and has a trivial normal bundle. So $S$ has a closed neighbourhood $N\subset\mathbb R^n$, whose thickness may decrease at infinity, that is diffeomorphic to $S\times B$, where $B$ is the closed unit ball in $\mathbb R^{n-2}$ and $S$ corresponds to $S\times\lbrace0\rbrace$. We write $(x,r)$ for the points of $N$. Let $h_1$ be a Riemannian metric on $\mathbb R^n$ that equals $h'+\lvert dr\rvert^2$ on $N$. It exists because this metric is defined on a slightly larger neighbourhood as well. Extend $u$ to $N$ by $u(x,r)=u(x)$. Since closed bounded subsets of $S$ are compact, the subsets of $N$ with $u\le c$ are compact. So $u$ extends to a positive smooth function on $\mathbb R^n$ with the same property. We denote it by $u$ as well.

*The metric.* Let $\chi:[0,1]\to[0,1]$ be smooth with $\chi=1$ on $[0,\frac13]$ and $\chi=0$ on $[\frac23,1]$, and let $\beta:(0,\infty)\to(0,1]$ be smooth with $\beta(c)\le1/c$. Put

```math
h=\delta^{-2}h_1,\qquad \delta=\chi(|r|)+(1-\chi(|r|))\beta(u)\ \text{ on } N,\qquad \delta=\beta(u)\ \text{ outside } N .
```

This is a smooth metric with $h\ge h_1$. With the covariant derivative $\nabla$ and the Laplace operator $\Delta$ of $h_1$ its Ricci tensor is given by the *conformal formula*

```math
\mathrm{Ric}(h)=\mathrm{Ric}(h_1)+(n-2)\frac{\nabla d\delta}{\delta}+\Bigl(\frac{\Delta\delta}{\delta}-(n-1)\frac{|d\delta|^2}{\delta^2}\Bigr)h_1 .
```

Since $h_1=\delta^2h$, it is bounded with respect to $h$ if $\delta^2\mathrm{Ric}(h_1)$, $d\delta$ and $\delta\nabla d\delta$ are bounded with respect to $h_1$. On $N$ this holds because $h'+\lvert dr\rvert^2$ has bounded curvature, $u$ has bounded first and second derivatives, and we may choose $\beta$ with bounded first and second derivatives. Outside $N$ we have $\delta=\beta(u)$. There the norms of $\mathrm{Ric}(h_1)$, $du$ and $\nabla du$ are bounded on each compact set of points with $u\le c$, so the three expressions are bounded if $\beta$, $\lvert\beta'\rvert$ and $\lvert\beta''\rvert$ decrease fast enough. In the same way the norm of $du$ with respect to $h$, which is $\delta$ times its norm with respect to $h_1$, is bounded on all of $\mathbb R^n$. So $u$ is bounded on bounded sets of $(\mathbb R^n,h)$, such sets lie in compact sets of points with $u\le c$, and $h$ is complete.

*Distances.* On $S$ the metric $h$ induces $h'$, so $d_h\le d'$ on $S$. Consider a curve from $x$ to $y$ with $x,y\in S$. If it stays in $N$, it is at least as long as its projection to $S$, because $h\ge h'+\lvert dr\rvert^2$. Otherwise let $(z,r)$ be the last point with $\lvert r\rvert=\frac23$ before the curve leaves $N$ for the first time. The part up to this point has length at least $d'(x,z)$. Then the curve covers a length of at least $\frac13$ for $h_1$ in the region $\frac23\le\lvert r\rvert\le1$, where $\delta=\beta(u)\le\frac13(1+\varrho)^{-1}$. Since $\varrho$ decreases at most by the length covered for $h_1$, this costs at least

```math
\int_0^{1/3}3\bigl(1+\varrho(z)-\sigma\bigr)d\sigma=\varrho(z)+\tfrac56 .
```

The same estimate holds for the last part of the curve, from a point $(z',r')$ on. The whole curve is longer than $d'(x,z)+\varrho(z)+\varrho(z')+d'(z',y)\ge d'(x,y)$. $\square$

**Proof of Theorem 2.** We first show that the surface $S$ of the section on the [hyperbolic surface](#a-hyperbolic-surface), where $Q$ consists of funnels, is diffeomorphic to a closed subset of $\mathbb R^3$. Number the vertices of $D$ by $k=1,2,\dots$, place them at the points $(k,k^2,k^3)$ and join them by straight segments for the edges. If the vertex number $k$ has only two edges, attach the vertical ray from $(k,k^2,k^3)$ downwards. Segments meet only in common endpoints, because no four points of the curve $(k,k^2,k^3)$ lie in a plane. Rays meet segments only in common endpoints, because the projections of the segments are chords of a parabola. Every bounded set meets finitely many segments and rays, since a segment that meets it has an endpoint with bounded $k$ and every vertex has at most three edges. So the union is a closed set.

The boundary of a thin neighbourhood consists of a sphere with three holes for each vertex, of a tube for each edge and of an infinite tube for each ray. The surface $S$ is assembled in the same way from pairs of pants and funnels. Both surfaces are oriented. Any two holes of a sphere with three holes can be exchanged by an orientation-preserving diffeomorphism, and orientation-preserving diffeomorphisms of a circle are isotopic to the identity. So the two surfaces are diffeomorphic.

Let $h_0$ be the metric of Lemma 5, and let $\mathrm{Ric}(h_0)\ge-(n-1)\lambda^2h_0$ with $\lambda > 0$. The metric $h=\lambda^2h_0$ has the same Ricci tensor, so $\mathrm{Ric}(h)\ge-(n-1)h$. By Lemma 1 the metric $e^{2t}(-dt^2+h)$ on $\mathbb R^{n+1}$ is globally hyperbolic and satisfies the dominant and the strong energy condition. By Proposition 1 and Lemma 5 the map $p\mapsto(\lambda t_p,x_p)$ is a strict embedding of $\mathcal P$, and its image is closed and discrete because $S$ is closed in $\mathbb R^n$. As before, $\mathcal P$ contains every countable causal set. $\square$

## Static spacetimes

The spacetimes of Theorems 1 and 2 expand from a beginning at $T=e^t=0$, at finite proper time in the past. In Theorem 2 the energy density grows like $T^{-2}$ there. The same embeddings work for the static metric $-dt^2+h$, but it violates the null energy condition, because near $S$ the Ricci curvature of $h$ is negative in the directions tangent to $S$.

**Proof of Proposition 2.** Let $F=H^{n-1}/\Gamma$ be as in the proof of Theorem 1, with $n$ replaced by $n-1$, so that $S\subset F$. Let $h_F$ be its metric. Consider on $\mathbb R\times(0,\infty)\times F$ with the coordinates $t$ and $\xi$ the *static metric*

```math
g=e^{2\xi^2}\Bigl(\frac{-\xi^2dt^2+d\xi^2}{1+\xi^2}+h_F\Bigr)
=\frac{\xi^2e^{2\xi^2}}{1+\xi^2}\Bigl(-dt^2+\frac{d\xi^2}{\xi^2}+(1+\xi^{-2})h_F\Bigr).
```

*Causal structure.* By the second form, $g$ has the causal relations of $-dt^2+\bar h$ with $\bar h=\xi^{-2}d\xi^2+(1+\xi^{-2})h_F$. The metric $\bar h$ is complete, because $\bar h\ge(d\log\xi)^2+h_F$. So $g$ is globally hyperbolic by Lemma 1.

*Embedding.* Put $k_e=2^{i+3}$ for the edge $e=e_i$ of $D$, and assign to $p\in\mathcal P$ the event with $t=t_p$, with $\xi=k_e$ for $e=e_p$, and with the position $x_p\in S\subset F$. If $p$ and $q$ are incomparable, the distance of their positions for $\bar h$ is at least $d'(x_p,x_q) > \lvert t_q-t_p\rvert$.

Let $p\prec q$. We lift the curve from $x_p$ to $x_q$ in the proof of Proposition 1. On the geodesic $\gamma_f$ of an edge $f$ we take $\xi=k_f$. Lengths increase there by the factor $(1+k_f^{-2})^{1/2} < 2$. Let the curve in $Y_v$ from $\gamma_e$ to $\gamma_f$ have length $l$. By the choice of lengths and Lemma 4 we have $l\ge k_e+k_f$. At the point with arc length $\sigma$ take $\xi=\min(k_e+\sigma,k_f+l-\sigma)$. Then $\xi$ runs from $k_e$ to $k_f$, and the lifted curve has the speed $(1+2\xi^{-2})^{1/2}\le1+\xi^{-2}$ with respect to $\bar h$. Since the integral of $\xi^{-2}$ from $k_e$ to infinity is $1/k_e$, its length is at most $l+1/k_e+1/k_f$.

Apart from $\frac12L_e+\frac12L_f$, the lengths of this curve and of the parts on $\gamma_e$ and $\gamma_f$ add up to at most $\ell_e+\ell_f+1/k_e+1/k_f$ plus the length of the third boundary geodesic of $Y_v$. This is still less than $\varepsilon_v$, because $\ell_e+1/k_e\le2^{-i-2}$ for $e=e_i$. As in Proposition 1 the distance of the two positions is less than $t_q-t_p$. By Lemma 1 we have a strict embedding. Its image is closed and discrete.

*Energy conditions.* In an orthonormal frame adapted to the product the Ricci tensor is diagonal. Denote its entries in the directions of $t$, $\xi$ and $F$ by $r_t$, $r_\xi$ and $r_F$, and the component of $\mathrm{Ric}(g)-\frac12Rg$ in the direction of $t$ by $G$. With $\omega=e^{-2\xi^2}$ a direct computation gives the *curvature entries*

```math
\begin{aligned} r_t&=\omega\Bigl(2(n-1)(1+2\xi^2+2\xi^4)+4(1+\xi^2)-\frac2{1+\xi^2}\Bigr),\\ r_t+r_\xi&=4(n-1)\omega\xi^4,\\ r_t+r_F&=\omega\Bigl(n-2+\frac{2\xi^2}{1+\xi^2}\Bigr),\\ G&=-\tfrac12(n-1)\omega(1+2\xi^2)\bigl(n+2+2(n-2)\xi^2\bigr). \end{aligned}
```

One way to check them is as follows. Let $y$ be the proper distance along $\xi$, so that $dy=e^{\xi^2}(1+\xi^2)^{-1/2}d\xi$, and write the metric as $-V^2dt^2+dy^2+A^2h_F$ with $V=\xi e^{\xi^2}(1+\xi^2)^{-1/2}$ and $A=e^{\xi^2}$. With derivatives in $y$ the entries of every metric of this form are

```math
\begin{aligned} r_t&=\frac{V''}V+(n-1)\frac{A'V'}{AV},\qquad r_\xi=-\frac{V''}V-(n-1)\frac{A''}A,\\ r_F&=-\frac{A''}A-\frac{A'V'}{AV}-(n-2)\frac{1+A'^2}{A^2}. \end{aligned}
```

The first three curvature entries are nonnegative. Hence $\mathrm{Ric}(g)(X,X)\ge0$ for all timelike $X$, and $G < 0$. All four quantities are bounded. With a cosmological constant the energy density $\mu$ and the principal pressures $p_i$ satisfy

```math
8\pi(\mu+p_i)=r_t+r_i\ge0,\qquad 8\pi(\mu-p_i)=2G-(r_t+r_i)-2\Lambda .
```

If $-\Lambda$ is sufficiently large, both expressions are nonnegative for all $i$, which is the dominant energy condition. For $\Lambda=0$ the energy density $G/8\pi$ is negative. $\square$

**Remarks.** The metric is regular. Its curvature is bounded and tends to zero for $\xi\to\infty$, at infinite proper distance. Hence it violates the strong energy condition for $\Lambda < 0$, which requires $\mathrm{Ric}(g)(X,X)\ge-2\Lambda/(n-1)$ for unit timelike $X$. At $\xi=0$ it has a horizon like that of uniformly accelerated observers and extends smoothly beyond it, because $-\xi^2dt^2+d\xi^2$ is flat and the other terms are smooth functions of $\xi^2$.

Extra dimensions can replace the cosmological constant. For $\Lambda=0$ the product with a round two-sphere of radius $a$ adds $1/(8\pi a^2)$ to the energy density and subtracts it from the pressures $p_i$, while the pressure along the sphere does not depend on $a$. Since all curvature entries are bounded, the product satisfies the dominant and the strong energy condition for small $a$. It has dimension $n+3\ge6$, it is globally hyperbolic for the same reason as before, and the same events over a fixed point of the sphere give the embeddings.

**Proof of Proposition 3.** Suppose that the weak energy condition holds with some $\Lambda\ge0$. The energy density with respect to the direction of $t$ is $(\frac12R_A-\Lambda)/8\pi$, where $R_A$ is the scalar curvature of $dy^2+A^2h_F$. Hence $R_A\ge0$, which is the *density inequality*

```math
2AA''+(n-2)(A'^2+1)\le0 .
```

So the second derivative of $A^{n/2}$, which is $\frac n4A^{n/2-2}(2AA''+(n-2)A'^2)$, is negative. The positive function $A^{n/2}$ is strictly concave. If the interval $J$ were unbounded, for instance to the right, $A$ would grow at most linearly, and the density inequality would give $A''\le-c/y$ with $c > 0$ for large $y$. Then $A'\to-\infty$, which contradicts $A > 0$. So $J$ is bounded, and $A^{n/2}$ is bounded below by a multiple of the distance from the end near each end. Since $2/n < 1$, the integral of $1/A$ over $J$ converges at both ends.

The integral of $1/V$ diverges at both ends. Otherwise light rays along $y$ would reach the end in finite time $t$, and the set of events between two events $(t,y,x)$ and $(t',y,x)$ with sufficiently large $t'-t$ would not be compact.

Put $f=V/A$. The weak energy condition implies the null energy condition. For the null vectors in the plane of the direction of $t$ and a direction of $F$ a direct computation turns it into the *null inequality*

```math
(A^nf')'\ge(n-2)A^{n-2}f > 0 .
```

Indeed, the formulas above give $A^nf(r_t+r_F)=(A^nf')'-(n-2)A^{n-2}f$. So $A^nf'$ is strictly increasing. Then $f'$ changes its sign at most once, and $f$ has a limit in $[0,\infty]$ at each end. If a limit were positive, we would have $V\ge cA$ near this end with $c > 0$, and the integral of $1/V$ would converge. So $f$ tends to zero at both ends. Since $f > 0$, there is a point near the left end with $f' > 0$. By the null inequality $f'$ remains positive to the right of it, and $f$ cannot tend to zero at the right end. This is a contradiction. $\square$

## Two space dimensions

Two edges of a graph are called *independent* if they have no common endpoint.

**Lemma 6.** Let $I(G)$ have an embedding into a globally hyperbolic spacetime $M$ of any dimension with Cauchy surface $S$. Then there is a continuous map $\psi$ of the graph $G$ into $S$ such that $\psi(e)$ and $\psi(f)$ are disjoint for independent edges $e$ and $f$. The sets $\psi(e)$ are images of piecewise smooth curves.

*Proof.* By the theorem of [Bernal and Sánchez (2005)](https://doi.org/10.1007/s00220-005-1346-1), $M$ is isometric to $\mathbb R\times S$ with a metric for which the curves $\tau\mapsto(\tau,x)$ with fixed $x\in S$ are timelike. Let $A_v$ and $B_e$ be the events of the vertex $v$ and of the edge $e$, and let $\psi(v)$ be the projection of $A_v$ to $S$. For an edge $e$ with endpoints $u$ and $v$ choose causal curves from $A_u$ and from $A_v$ to $B_e$. Their projections to $S$, joined at the projection of $B_e$, form the path $\psi(e)$ from $\psi(u)$ to $\psi(v)$.

Let $e$ and $f$ be independent, and suppose that $x\in S$ lies on both paths. Then $(\tau_1,x)$ lies on a causal curve from $A_u$ to $B_e$ and $(\tau_2,x)$ on a causal curve from $A_v$ to $B_f$, where $u$ is an endpoint of $e$ and $v$ an endpoint of $f$. If $\tau_1\le\tau_2$, then $A_u\le(\tau_1,x)\le(\tau_2,x)\le B_f$, since $\tau\mapsto(\tau,x)$ is timelike. But $u$ is no endpoint of $f$, so $u$ and $f$ are incomparable, a contradiction. If $\tau_2\le\tau_1$, the same argument gives $A_v\le B_e$, again a contradiction. $\square$

**Proof of Theorem 3(i).** In dimension two homeomorphic smooth surfaces are diffeomorphic. So we may regard the Cauchy surface as an open subset of the sphere. The image of $\psi$ has measure zero, and we may regard it as a compact subset of the plane. Images of independent edges are disjoint and compact, hence they have positive distance. A small perturbation of $\psi$ is a drawing of $G$ in the plane in general position in which independent edges do not cross. By the theorem of Hanani and Tutte ([Schaefer 2013](https://doi.org/10.1007/978-3-642-41498-5_10)), a graph is planar if it has a drawing in which independent edges cross an even number of times. So $G$ is planar. $\square$

**Proof of Theorem 3(ii).** Suppose that the incidence order of the disjoint union of $G_0,\dots,G_m$ has an embedding, where each $G_i$ is a copy of $K_5$. Edges of different copies are independent. Hence the sets $\psi(G_i)$ are pairwise disjoint. They are compact, connected and of measure zero, so there are pairwise disjoint compact connected surfaces $\Sigma_i\subset\Sigma$ with nonempty boundary and $\psi(G_i)\subset\Sigma_i$. The intersection number of two classes in $H_1(\Sigma;\mathbb Z_2)$ is the parity of the number of crossings of two curves that represent them.

Suppose that for every $i$ there are classes $\alpha_i,\beta_i\in H_1(\Sigma_i;\mathbb Z_2)$ with intersection number $\alpha_i\cdot\beta_i=1$. Classes of different $\Sigma_i$ have intersection number zero. Hence the $m+1$ classes $\alpha_i$ are linearly independent in $H_1(\Sigma;\mathbb Z_2)$, and $m+1\le\nu$, which is false for $m=\nu$. If $\Sigma$ is orientable, then $\alpha_i\cdot\alpha_i=\beta_i\cdot\beta_i=0$, all $2(m+1)$ classes $\alpha_i,\beta_i$ are linearly independent, and $2(m+1)\le\nu$, which is false for $m=\frac12\nu$. So for some $i$ the intersection form of $\Sigma_i$ vanishes. By the classification of surfaces $\Sigma_i$ is then a sphere with holes, and $G_i$ is planar by the proof of (i), which is false. $\square$

**Proof of Theorem 3(iii).** Let $S_\infty$ be a connected surface of infinite genus. We construct $S$ as in the section on the [hyperbolic surface](#a-hyperbolic-surface) homeomorphic to $S_\infty$.

*Construction.* Exhaust $S_\infty$ by compact connected surfaces $K_1\subset K_2\subset\cdots$ with boundary, each in the interior of the next one, such that no component of $S_\infty\setminus K_j$ has compact closure and $K_1$ has negative Euler characteristic. Finitely many surfaces of finite genus, glued along finitely many curves, form a surface of finite genus. So we can choose components $U_j$ of $S_\infty\setminus K_j$ of infinite genus with $U_1\supset U_2\supset\cdots$. Choose a closed disc $B_k$ in the intersection of $U_k$ and the interior of $K_{k+1}$, for every $k$. Remove the interiors of all these discs from $S_\infty$ and call the rest $Q$. Let $v_1,v_2,\dots$ be the vertices of $D$ with two edges. Glue $Q$ to the surface $S_0$ by identifying the boundary of $B_k$ with the curve $c_v$ of $v=v_k$ for all $k$, and call the result $S$. The gluings shall respect the orientations of $S_0$ and $S_\infty$ if $S_\infty$ is orientable. If only some $U_i$ is orientable, this is required with $U_i$ in place of $S_\infty$ for all $k\ge i$, where $i$ is the smallest possible number.

*The topology of S.* An *end* of a noncompact surface is, for an exhaustion as above, a decreasing sequence of components of the complements. By the classification theorem ([Richards 1963](https://doi.org/10.1090/S0002-9947-1963-0143186-0)) a connected noncompact surface is determined up to homeomorphism by its genus, its orientability and the space of its ends, together with the information for which ends all these components have infinite genus and for which they are all nonorientable.

Let $K_j'$ be the union of three parts. The first part is $K_j$ without the discs $B_k$ with $k < j$. The second part consists of the pairs of pants of the vertices $v_k$ with $k < j$. The third part consists of those components of the rest of $S_0$ that contain none of the curves that belong to the vertices $v_k$ with $k\ge j$. In its column a vertex of $D$ with three edges lies between two vertices with two edges. So these components consist of at most two pairs of pants each. There are finitely many of them, because each of them borders on the pair of pants of some $v_k$ with $k < j$. Hence $K_j'$ is compact. For large $j$ it contains any given $Y_v$ and all its neighbours, so the interiors of the $K_j'$ cover $S$, and a subsequence is an exhaustion as above.

The components of $S\setminus K_j'$ are those of $S_\infty\setminus K_j$, except that $U_j$ is replaced by the union of two sets, $U_j$ without the discs $B_k$ with $k\ge j$, and the remaining part of $S_0$. This union is connected and has infinite genus, and it is orientable exactly if $U_j$ is. So $S$ and $S_\infty$ agree in all data and are homeomorphic. There is one further case. If $S_\infty$ is not orientable, but $S_\infty\setminus K_j$ is for some $j$, the theorem also needs the parity of the number of crosscaps. It is the parity of the Euler characteristic of $K_j$ with its boundary curves closed by discs, and gluing the orientable surface $S_0$ does not change it.

*The metric.* The surface $Q$ is a union of pairs of pants and half-open annuli with disjoint interiors, see [Álvarez and Rodríguez (2004)](https://doi.org/10.1112/S0024610703004836) for orientable surfaces. Indeed, every component of $K_{j+1}\setminus K_j$ has at least two boundary curves, because no component of $S_\infty\setminus K_j$ has compact closure. So it is an annulus or a union of pairs of pants, and the same holds after the disc $B_j$ has been removed. In the nonorientable case some boundary curves of the pairs of pants are glued to themselves by the antipodal map. Annuli are joined to neighbouring pieces, and an infinite chain of annuli is a half-open annulus. Let the boundary curves of $Q$ have the lengths $\ell(c_v)$ and the other curves of the decomposition the length one, and take the metrics of curvature $-1$ on the pairs of pants and funnels for the annuli. Then $S$ is as in the section on the hyperbolic surface, and Proposition 1 holds. Geodesics glued to themselves do not affect its proof.

As in Theorem 1, $S$ is a quotient of $H^2$ by a group $\Gamma$ of isometries, which may now include reversals of the orientation, and the metric $e^{2t}(-dt^2+h')$ on $\mathbb R\times S$ is the flat metric of $C/\Gamma$. By Lemma 1 it is globally hyperbolic, and $p\mapsto(t_p,x_p)$ is a strict embedding of $\mathcal P$ with closed and discrete image. By Lemma 3 this proves (iii). $\square$

**Remarks.** Part (ii) uses copies of $K_5$ and no graph of large genus, because the theorem of Hanani and Tutte fails on the orientable surface of genus four ([Fulek and Kynčl 2019](https://doi.org/10.1007/s00493-019-3905-7)). Part (ii) also follows from Lemma 6 and a theorem of [Schaefer and Štefankovič (2013)](https://doi.org/10.1007/978-3-319-03841-4_17). They proved that the least genus, or Euler genus, of a surface on which a graph can be drawn with even numbers of crossings of independent edges adds up over the components of the graph. The counting step above is a special case of this.

Infinite genus is not sufficient for every metric. Let $S$ be a surface of infinite genus with a complete metric $h$ of curvature $-1$ in which all balls of radius one are discs, for instance a suitable infinite covering of a closed surface. In the spacetime $(0,\frac1{10})\times S$ with the metric $-dt^2+h$ the paths $\psi(e)$ of Lemma 6 are shorter than $\frac15$. So $\psi(K_5)$ lies in a disc, and $I(K_5)$ has no embedding by the proof of Theorem 3(i).

**Dimension 1+1.** Here $S$ is a line or a circle, and $I(K_4)$ has no embedding. The points $\psi(v)$ would differ, as events with the same position are comparable. Let $v_1,v_2,v_3,v_4$ be their order on the line, or their cyclic order on the circle, and let $e$ be the edge between $v_1$ and $v_3$ and $f$ the edge between $v_2$ and $v_4$. Then $\psi(e)$ contains $\psi(v_2)$ or $\psi(v_4)$ and meets $\psi(f)$, which contradicts Lemma 6. $\square$

## Books on a contact graph

Let $B$ be a finite graph whose vertices are books. The entries of each book are totally ordered. Let the order $\prec$ on all entries be the transitive closure of these orders and of relations $x\prec y$ between entries of two books that are joined by an edge of $B$, and suppose that it has no cycles.

**Proposition 4.** Let $G$ be a finite graph without loops and multiple edges, and suppose that some of the entries have exactly the relations of $I(G)$.

* (i) If $B$ is planar, then $G$ is planar.
* (ii) If $B$ can be drawn without crossings on a closed orientable surface of genus $g$, then $G$ is not the disjoint union of $g+1$ copies of $K_5$.

*Proof.* Let $A_v$ and $B_e$ be the entries of the vertex $v$ and of the edge $e$ of $G$. For an edge $e$ with endpoints $u$ and $v$ choose chains of the generating relations from $A_u$ and from $A_v$ to $B_e$. Successive entries of a chain lie in the same book or in two books that are joined by an edge of $B$. So the two chains define a walk $\psi(e)$ in $B$ from the book of $A_u$ over the book of $B_e$ to the book of $A_v$.

Let $e$ and $f$ be independent, and suppose that $\psi(e)$ and $\psi(f)$ have a book in common. Then this book contains an entry $x$ of a chain from some $A_u$ to $B_e$ and an entry $y$ of a chain from some $A_v$ to $B_f$, where $u$ is an endpoint of $e$ and $v$ an endpoint of $f$. Entries of one book are comparable or equal. If $x\preceq y$, then $A_u\preceq x\preceq y\preceq B_f$, but $u$ is no endpoint of $f$, a contradiction. If $y\preceq x$, the same argument gives $A_v\preceq B_e$, again a contradiction. So the walks of independent edges have no common vertex in $B$.

Draw $B$ without crossings in the plane or on the surface, with piecewise smooth edges. Then the images of the walks of independent edges are disjoint. So $\psi$ has the properties of Lemma 6, and the proofs of Theorem 3(i) and 3(ii) apply. In (ii) we have $\nu=2g$. $\square$

**Application to level-indexed repair.** Each home has two registers, one in each of two lanes, and each register keeps a book. A door of a register leads to the register of the opposite lane in a neighbouring home, or to a collector, which keeps no book. The generating relations are the order of each book and the relation of an issue to its receipt. Hence Proposition 4 applies. The graph $B$ is a part of the graph whose vertices are all registers and in which each side of two homes gives two contacts.

*Complete spheres.* A sphere with $N$ homes has $2N$ registers and $3N$ contacts. It has $\frac12N+2$ corners, and $5$ homes meet at twelve of them and $6$ at each other one. A step around a corner changes the lane. So a ring of $6$ homes gives two closed rings of $6$ registers, and a ring of $5$ homes gives one closed ring of $10$ registers. Attach a disc to each of these rings. The result is a closed surface, which inherits the orientation of the sphere. It is connected, because a ring of $5$ homes connects the two lanes. Its Euler characteristic is

```math
2N-3N+2\Bigl(\tfrac12N+2-12\Bigr)+12=-8 ,
```

so its genus is $5$. By Proposition 4(ii) the incidence order of six disjoint copies of $K_5$ does not occur in the recorded order of a run on a complete sphere. At Level 0 one copy occurs for every opening with at least four units per register, as the [next section](#one-copy-at-level-0) shows. Whether two to five disjoint copies can occur is open.

*One book per home.* Suppose that the two books of each home are joined into one, in any way that creates no cycle. Then Proposition 4 applies with the graph $B$ whose vertices are the homes and whose edges are the sides between neighbouring homes. This graph is planar, because the homes tile a sphere: put a vertex into each home and join neighbouring homes across their common side. By (i) the order $I(K_5)$ does not occur in any run on a complete sphere if the books are read in this way.

*The bounded Level 202 patch.* Its $3226$ homes form a disc that contains one corner with $5$ homes. The graph of its registers has $6452$ vertices and $9500$ contacts. It is connected, and the same attachment of discs, including one disc for the closed walk along the boundary, gives $3050$ discs. The Euler characteristic is $6452-9500+3050=2$. So the surface is a sphere, and the graph is planar. By Proposition 4(i) the order $I(G)$ of a graph $G$ that is not planar does not occur in the recorded order of a run on this patch. The [program](check.py) counts the rings in the files of the law.

## One copy at Level 0

**Lemma 7.** Let $A_1,\dots,A_5$ be elements of a partially ordered set, and for each two indices $i < j$ let $B_{ij}$ be an element that follows $A_i$ and $A_j$ and none of the other three. Then these fifteen elements are different and have exactly the relations of $I(K_5)$.

*Proof.* Suppose that $A_i\preceq A_j$ for some $i\neq j$, and let $k$ be a third index. The element that belongs to $j$ and $k$ follows $A_j$ and hence $A_i$, a contradiction. Suppose that $B\preceq B'$ for the elements of two different pairs. Then $B'$ follows both elements of the pair of $B$, and one of them is not in the pair of $B'$, a contradiction. Suppose that $B_{ij}\preceq A_k$. Then $A_i\prec A_k$ and $A_j\prec A_k$. At least one of $i$ and $j$ differs from $k$, which contradicts the first step. $\square$

The lanes of the registers alternate, beginning with lane 0. In one *half service* the registers of one lane pay, and those of the other lane receive. A register with $s$ units pays $\min(3,\max(0,s-1))$ units in its half service, each through another door ([rule](../../SPEC.md#opening-and-service)). Write $(h,l)$ for the register of home $h$ in lane $l$.

**Proposition 5.** Let every working register of a complete sphere of Level 0 start with at least four units. For every placement of the sources, every choice of the first doors and every priority of the receivers, the entries of the first two half services contain fifteen entries with exactly the relations of $I(K_5)$. These entries keep exactly the same relations if every influence that can pass over one contact in each half service is counted, whether a payment is made or withheld.

*Proof.* The sphere has 20 homes, five at each of its twelve corners. Exactly one home is a collector ([rule](../../RULE.md)). Let $h_1,\dots,h_5$ be the homes around a corner $c$ in cyclic order, with indices modulo five. Let $o_j$ be the neighbour of $h_j$ that does not touch $c$. The homes $h_j,h_{j+1},o_j,o_{j+1}$ have a corner in common. Let $p_j$ be the fifth home at this corner. These are fifteen different homes, and the other five are those around the corner opposite to $c$. The collector home has three corners. Choose $c$ opposite to one of them. Then the fifteen homes work. Their neighbours are as follows.

| Home | Neighbours |
|---|---|
| $h_j$ | $h_{j-1}$, $h_{j+1}$, $o_j$ |
| $o_j$ | $h_j$, $p_{j-1}$, $p_j$ |
| $p_j$ | $o_j$, $o_{j+1}$ and a home $q_j$ at the corner opposite to $c$ |

In the first half service every working register of lane 0 has at least four units. So it pays one unit through each door. In the second half service the same holds for lane 1, whose registers have only received. Until the second half service the books of lane 0 contain payments alone.

Let $A_j$ be the first entry of $(h_j,0)$. For the pair $j-1,j+1$ let $B$ be the last receipt of $(h_j,1)$ in the first half service. It follows payments of lane 0 at $h_{j-1}$, $h_{j+1}$ and $o_j$, and the payments before them in the same books. So it follows $A_{j-1}$ and $A_{j+1}$ and none of the other three.

For the pair $j,j+1$ let $B$ be the last receipt of $(p_j,0)$ in the second half service. It follows payments of $(o_j,1)$, of $(o_{j+1},1)$ and, if $q_j$ works, of $(q_j,1)$. Before its payments $(o_j,1)$ has received from lane 0 at $h_j$, $p_{j-1}$ and $p_j$, so these payments follow $A_j$ and none of the other four. In the same way those of $(o_{j+1},1)$ follow $A_{j+1}$ alone. The register $(q_j,1)$ can have received only from $p_j$ and from two homes around the corner opposite to $c$. So $B$ follows $A_j$ and $A_{j+1}$ and none of the other three.

The pairs $j-1,j+1$ and the pairs $j,j+1$ are all ten pairs. Lemma 7 gives the first statement.

Now count every influence that can pass over one contact in each half service, paid or withheld. Influence passes from earlier to later, so this gives again an order on the entries, and it contains the recorded one. In the first half service $(h_j,1)$ can be influenced only from lane 0 at its three neighbours. In the second one $(p_j,0)$ can be influenced only from $(o_j,1)$, $(o_{j+1},1)$ and $(q_j,1)$, and these only from the registers named above. So each $B$ follows the same two of the five also in this larger order, and Lemma 7 applies to it. $\square$

At higher levels this construction is not available, because $h_j$, $h_{j+1}$, $o_j$ and $o_{j+1}$ then meet at a corner with six homes. The [program](occurrence.py) checks the proposition on ten openings and lists fifteen entries for runs of Levels 1 to 3.
