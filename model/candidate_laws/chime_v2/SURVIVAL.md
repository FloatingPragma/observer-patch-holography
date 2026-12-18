# The first stopping pass exceeds every sublinear pass horizon with high probability

**1 · Substrate.** Let \(N=20\,4^L\) be the number of homes on a fully enrolled Chime II sphere. Draw independent opening loads with probabilities \((1,5,1)/7\), use independent priorities and fresh fair odd splits, and perform the original vacancy and double check at opening and after each pass. For any deterministic integer sequence \(H_N=o(N)\),
\[
 \Pr(T\le H_N)\longrightarrow 0.
\]
In particular a full prefix of \(\lfloor N^{3/4}\rfloor\) passes is present with probability tending to one. This is an ideal-law result uniform in fixed legal priority orders. It neither asserts that the particular four recorded prefixes are that long nor conditions a probability law on survival.

## Maximal estimate on the actual prefixes

Use the stopped-innovation inequality proved in [the signed load analysis](NATIVE_LOAD.md#the-actual-stopped-readings). Write \(V=\|Bf\|^2\). Each deterministic increment of \(f^TY\) over \(n\) passes has variance proxy \(nV\). For \(H\ge1\), round \(H\) up to a power of two \(M<2H\). At depth \(k\), divide \([0,M]\) into \(2^k\) equal dyadic intervals. By a union bound and integration of the two-sided exponential tail, the maximum absolute increment \(A_k\) over these intervals satisfies
\[
 E A_k^2\le 2 M 2^{-k} V\big(1+\log(2^{k+1})\big).
\]
Indeed, integrate the minimum of 1 and \(2^{k+1}\exp(-u/(2M2^{-k}V))\) over squared thresholds \(u\ge0\). Any integer prefix tiles by at most one interval from each depth, including the whole interval at depth zero. The triangle inequality in \(L^2\) yields
\[
 \left\|\max_{j\le H\wedge T}|f^T(X_j-X_0)|\right\|_{L^2}
 \le C\sqrt{HV},\qquad
 C=2\sum_{k\ge0}2^{-k/2}\sqrt{1+(k+1)\log 2}<\infty.
\]
No independent-increment assumption enters. The zero-variation case follows by conservation.

## Why the stop cannot already have occurred

Fix any finite \(K\). Pick \(K\) nonnegative Lipschitz functions with nonempty positive interiors and disjoint compact supports strictly inside one original triangular face. For example use tents on separated disks. Sample each at the centres of the subdivided triangles and normalize each vector \(f_a\) to Euclidean length one. The planar face is used only to prove the existence of slowly varying weights on the specified subdivision. No physical ruler or new measurement is assumed.

With \(q=2^L\), the unnormalized squared norms grow as \(\Theta_K(q^2)\) by the equal-area mesh sums. Neighbour values before normalization differ by \(O_K(q^{-1})\), including across the boundary where the weights vanish for sufficiently fine meshes. Thus \(\max_i |f_a(i)|=O_K(q^{-1})\) and \(\|Bf_a\|^2=O_K(q^{-2})=O_K(N^{-1})\) by counting the \(3N/2\) contacts. For fixed \(K\) the maximal estimate makes all \(K\) readings differ from their opening values by \(o_P(1)\) simultaneously through \(H_N\wedge T\).

The opening centred loads are independent, symmetric and bounded with variance \(2/7\). The largest coefficient tends to zero, so the triangular-array central limit theorem applies by the bounded Lindeberg condition. Disjoint supports give independence across the \(K\) readings. Their joint limit consists of independent centred normals of variance \(2/7\).

At the stop the recorded loads minus one are either all nonnegative or all nonpositive. Every nonnegative weighted sum shares that weak sign. For any \(r>0\), if one opening sum exceeds \(r\) and another falls below \(-r\), a stop by \(H_N\) requires at least one change of magnitude at least \(r\). First let \(N\) tend to infinity, then let \(r\) decrease to zero. The limiting upper probability of an early stop is at most \(2^{1-K}\), the chance of equal signs in the independent normal limit. Finally take \(K\) arbitrarily large.

This proves availability of the prefix with high probability. It gives no upper bound on settlement and assigns no proper time to a pass. It transfers to another construction only if its opening, fresh conditional split law, local pass completeness and stop are preserved, including the absence of feedback from any additional records into these choices.
