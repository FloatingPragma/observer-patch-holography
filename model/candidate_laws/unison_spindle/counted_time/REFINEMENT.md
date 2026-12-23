# Why deeper copies of the same event cannot change the scaling

This is a structural result about the [parent imports](../../unison_loom/journal_range.py) of Unison Spindle and Loom on the [subdivided sphere](../../../law_support/chime/sphere.py). The [finite test](README.md) uses actual Level 2 receipts. Here we ask what would happen on a sequence of longer histories. The final law remains open.

## 1 · Substrate

Each home at a given version imports the preceding version of itself and its three neighbours. Each reachable interval includes an event once, regardless of the number of paths reaching it. Write $D_i(s,k)$ for the open interval with both tips at home $i$, starting at label $s$ and ending $k$ gaps later. At interior offset $t$ its members are exactly the homes within $\min(t,k-t)$ edges of $i$.

Let $N=2^L$ be the number of small edges along an original face at level $L$. There are absolute constants $c,C>0$ such that the number of homes in any graph ball of integer radius $r\ge1$ satisfies
$$
 c\min(r,N)^2\ \le |B(i,r)|\ \le C\min(r,N)^2 .
$$

To see the upper bound, make a counting drawing of a regular icosahedron of edge $N$ with flat subdivided faces. This uses only the incidence graph. Each move across an edge changes the triangle centre by at most one unit in the drawing. Triangles reached in $r$ moves lie in the ambient ball of radius $r+1$. Its intersection with each of the twenty original face planes has area at most $\pi(r+1)^2$. Divide by the common small triangle area $\sqrt3/4$ and also bound by the total $20N^2$.

For the lower bound choose the largest power of two $d\le\min(N,1+r/3)$. The ancestor triangle of side $d$ containing the starting home has $d^2$ small triangles. Any two can be joined inside it with at most $3(d-1)$ crossings. Connect generic interior points by a segment avoiding subdivision vertices. It crosses each of three families of $d-1$ internal parallel lines at most once per line. Thus the ball contains that entire ancestor and $d\ge\min(N,r)/6$.

## 2b · A necessary condition on clocks and volume

**Claim.** Suppose a family of these histories contains windows of $4K+1$ successive versions, where $K=mk$, $k\ge8$ and $m$ grows without bound. No common nonnegative weight per event can meet all of the following requirements throughout those windows, with constants independent of the window.

* Every home has positive additive elapsed times. At home $i$ the durations of all $k$-gap intervals in the window lie between $a_i$ and $B a_i$ for some $a_i>0$ and common finite $B$. Each $a_i$ can vary by home and window.
* At every centre and start, both $k$-gap and $K$-gap volumes agree within some fixed relative error $\epsilon<1$ with $C_i\tau^4$, where $\tau$ is the corresponding local elapsed time. The coefficient $C_i>0$ can vary by centre and window, remaining the same at the two scales and across starts there.
* Each volume is the sum of the weights inside the stated open interval. The weights may vary arbitrarily with address, label and window.

**Proof.** Number the window from 0 to $4K$. Form $H$ by adding the long volumes over all homes and starts $K,\ldots,2K-1$. Form $J$ by adding the short volumes over all homes and every available start. A long interval consists along the centre's history of $m$ consecutive short durations. Thus its target volume is at least $C_i m^4 a_i^4$. There are $K$ long starts and at most $4K$ short starts. Summing and cancelling the common positive sum of $C_i a_i^4$ gives
$$
 \frac HJ\ \ge\ \frac{1-\epsilon}{4(1+\epsilon)B^4}\,m^4 .
$$

Now reverse the summation. Fix any event used in $H$. There are at most $K$ long starts and at most $C\min(K,N)^2$ possible centres per start. This event is at least $K$ labels from either outer edge of the window. Every integer offset from $\lceil k/4\rceil$ through $\lfloor 3k/4\rfloor$ therefore gives an available short start. There are at least $k/4$ such offsets. At each, the event occurs for at least $c\min(k,N)^2/16$ centres. For each column separately the long multiplicity divided by the short multiplicity is at most
$$
 \frac{64 C}{c}\,\frac{K}{k}
 \left(\frac{\min(K,N)}{\min(k,N)}\right)^2
 \le \frac{64 C}{c}\,m^3.
$$
Columns absent from $H$ also satisfy the upper inequality. Multiply by the nonnegative weights and sum. The two bounds become incompatible as $m$ grows. This proves the claim.

The proof also excludes any fixed exponent above three under the corresponding assumptions. It does not show that the law supplies arbitrarily long windows, a rest frame, an accurate cubic law or small curvature errors. It imposes a condition on proposals that keep the parent intervals and seek a regular fourth-power regime across a growing range of scales.

## A test for a new decoder

Give two observer-defined regions and identify exactly which reported contributions each includes. If every contribution belonging to an event always enters together, its total is a single event weight and the obstruction applies under the hypotheses above. A decoder can instead predict different membership for contributions carried by the same report. That proposal needs independent comparisons establishing the regions and their weights. Neither the counting drawing nor the protocol labels supply physical distances or seconds.
