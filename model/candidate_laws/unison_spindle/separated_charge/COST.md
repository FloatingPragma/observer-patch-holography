# Can a fixed cost cover an isolated change on ever larger screens?

**No for the native screen norm at fixed normalization.** For a unit change separated from its compensation, each doubling of the isolation distance requires another positive contribution to the squared norm. There is also a finite alternative with the **same summed field** and bounded cost. It needs a growing number of layers. A [comparison with carried signs](DEPTH.md) tests how a hand could couple to that alternative.

These are design results for the central field of Unison Spindle and Loom and for a supplied alternative description. The final law remains open. See [measurements on the two native laws](README.md) for what the observers have established.

## 1 · Substrate

### One lower bound for all paths and circulations

Compare two reports. Let $q$ be their difference of load inventories and $e$ the corresponding change of the central field signal. The [balance law](../../unison_loom/ACTION.md) gives $De=q$ for oriented contact incidence $D$. It also fixes the central contribution to the quadratic norm as $\|e\|^2/12$. The norm of the change differs from the change in kinetic energy by a cross term with the initial field.

Take any home with change $Q\ne0$. Let $d$ be the fewest contacts to any other changed home. For $r<d$ let $b_r$ count the contacts leaving the ball of contact radius $r$. Each such boundary has signed sum $Q$. By Cauchy and Schwarz the sum of squares there is at least $Q^2/b_r$. Two radii use disjoint contacts since a step changes distance by at most one. For each dyadic width $s$ with $2s\le d$,

$$
\sum_{r=s}^{2s-1} \frac{Q^2}{b_r}
\ \ge\ \frac{Q^2 s^2}{\sum_{r=s}^{2s-1} b_r}
\ \ge\ \frac{Q^2}{144}.
$$

Here is a counting proof of the last inequality using only [the subdivision](../../../law_support/chime/sphere.py). Write $n=2^L$ for the number of fine sides along an original side. If $2s\le n$, coarsen to faces of side $2s$ in fine edges. On the coarse vertices put one on the three corners of the origin's coarse face and zero elsewhere. Average endpoints at every subdivision. Along each fine edge the change is at most $1/(2s)$, by midpoint subdivision. On crossing to an adjacent fine triangle its minimum vertex value can fall by at most that amount. The entire ball of radius $2s-1$ therefore lies in coarse faces incident to one of the three corners. At most six faces meet at each corner. This covers at most $18(2s)^2$ homes. If $2s>n$, the powers of two give $s\ge n$, and the entire sphere has only $20n^2$ homes. Every noncentral home has at most two edges going farther. This gives the bound on the boundary counts in both cases.

Consequently $\|e\|^2\ge Q^2\lfloor\log_2 d\rfloor/144$. The estimate uses no smooth radius. The same proof works with a nonzero lower bound on the **net** enclosed change in each shell. Screening that reduces this sum, changing the cost per contact or having additional channels for flux changes the question. Adding a local circulation cannot evade the estimate.

### A sharp scaling test with two prescribed homes

Use two adjacent original faces. In each, take the fine triangle at the apex opposite their shared base. Prescribe $+1$ and $-1$ at these two homes, zero elsewhere. This is a calculation of the least norm permitted by balance. It does not assert that every settlement has these endpoints.

Let $H_n=\sum_{k=1}^n 1/k$. Around the first apex take the first $k$ rows in all five incident original faces. This includes $5k^2$ triangles, and its outside boundary has $5k$ contacts. The other apex is outside. The boundaries share no contacts. The sum of squares is therefore at least $H_n/5$.

For an upper bound send a unit flow down the first face and up the second. In row $k$ the $k$ upright triangles hold $1/k$ each. Send these amounts straight into the $k$ inverted triangles between rows $k$ and $k+1$. Inverted triangle $i$ for $0\le i<k$ sends

$$
\frac{k-i}{k(k+1)},\qquad \frac{i+1}{k(k+1)}
$$

to upright triangles $i,i+1$ in the next row. Each now gets $1/(k+1)$. Across the common base send $1/n$ per contact. The squared sum for one side between rows is $1/k+(2k+1)/(3k(k+1))$. Counting both sides and the base gives $10H_n/3-5/(3n)-2/3$. Thus the minimum grows in proportion to $\log n$. The [checks](test_cuts.py) use exact rational flows, verify every adjacency and divergence and solve the full graph independently.

## 2a · Observer measurements

### What a column sum hides

As an alternative calculation take $h$ copies of the screen and join corresponding homes in consecutive copies. Place $q$ in the first copy. Use the same squared cost for every link. A reader gets the horizontal fields **summed** over copies. The vertical transfers cancel in that sum. Consequently the sum has divergence $q$ and the cost in squared units is at least $H_n/(5h)$ for the two specified homes.

The minimum norm field is a gradient. To see this, solve the graph Laplacian equation for the charge after fixing one potential. Subtract the gradient from any admissible field. The difference has zero divergence, hence zero inner product with the gradient. This argument works on both graphs. The sum of horizontal gradients is itself a gradient, so it equals the unique minimizing screen field for **every** $q$. A measured circulation can be kept separately, unchanged. The statements about costs concern only the minimum required by the sources.

### How many copies suffice?

In the preceding construction distribute row $k$ equally over $\min(k,h)$ layers. Keep this distribution while moving into the next row. For $k<h$, spread the result over one more layer there. At each of the $k+1$ upright triangles transfer $(z+1)/(k(k+1)^2)$ from layer $z$ to $z+1$ for $0\le z<k$, numbering from zero. The first $k$ layers each give up $1/(k(k+1)^2)$ per triangle, leaving $1/(k+1)^2$ everywhere.

The horizontal squared sum per side is at most $2/(k\min(k,h))$. The vertical transfers add at most $k/(k+1)^3$ for $k<h$ and zero thereafter. The final base costs at most one. Using $\sum_{k\ge1} k^{-2}\le2$ by integral comparison gives

$$
\frac{H_n}{5h}\le\min\|e_{\rm stack}\|^2\le 13+\frac{4H_n}{h}.
$$

Thus for this family **a bounded minimum is equivalent to bounded $H_n/h$**. In particular a number of layers proportional to the subdivision level suffices. [Rational tests](test_depth.py) check the construction with both capped and uncapped spreading. A fixed number of layers fails even if the transfer rule is changed while these source, contact and norm assumptions stay in force.

## 2b · Shared evidence

Both readers agree on the same minimum horizontal field after summation. The measured outward sums alone therefore cannot specify which cost to use. Preserving the original [action](../../unison_loom/ACTION.md) fixes its own norm. Replacing it by a stack is an additional physical assumption whose coupling needs a test. Neither minimum is a measurement of an intrinsic mass. There is no assumption here that graph separation measures physical range, that level counts elapsed time or that the alternate copies are observed spatial slices.
