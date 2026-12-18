# How many active comparisons reach the observers?

**1 and 2a · Availability under fair repair.** Let \(n=2^L\) subdivisions
per parent edge give \(N=20n^2\) triangular homes. Let \(T\) be the
number of active writes before settlement, possibly zero. For the
random opening of [Unison](../unison/candidate.py), including
[Counter](counter.py), and each fixed legal service order independent
of that opening and of the fresh signs,
\[
 \boxed{\quad t=t(n)\ge1,\quad t=o(n^2)
        \quad\Longrightarrow\quad \Pr(T>t)\longrightarrow1 .\quad}
\]
The failure bound below is exponentially small in \(n^2/t\) in this
regime. It applies in particular to any fixed multiple of \(n\) writes.
It gives no limiting survival probability at a fixed positive multiple
of \(n^2\).

Each active write supplies measurements and three load comparisons
per home. After [delivery](../unison/SPEC.md), home 0 and the last
home can check the same count, the opening, all signed transfers and
the stop word. \(T>t\) means the first \(t+1\) active writes were made.
This count excludes relay and seal traffic. Conversion to elapsed
proper time is separate. The result strengthens the [opening-window
availability argument](PATCH.md) only. The field approximation and
the [256-write memory estimate](MEMORY.md) have their own domains.

## The finite bound

For integer \(t\ge1\) set
\[
 H=\lceil\pi\sqrt{28t}\rceil,\qquad
 B=\left\lfloor\frac{n-1}{H}\right\rfloor,\qquad K=10B(B-1).
\]
Then
\[
 \Pr(T\le t)\ \le\
 \min\big\{1,\ 2e^{-K/56}+(2/e)^{K/2}\big\}.
\]
The bound is uniform over the prescribed orders, so independent
random ballots can be averaged out. The proof uses the fair
probability law. It does not assert a guarantee for every random seed
or for schedules chosen by inspecting outcomes.

### 1. A bound on changes of a spatial sum

Write \(X_i=\text{load}_i-1\). Initially these variables are independent
with masses \(1/7,5/7,1/7\) at \(-1,0,1\). On every contact the
[load rule](../chime/sphere.py) averages the two entries, then assigns
the odd remainder by a fresh fair sign. In Counter the common signal
in the two opening reports cancels from their difference. Neither the
field nor the counter changes that sign law.

For the proof only continue through \(t\) full writes with fresh signs
even if the actual program stops. Once the charges have only one
weak sign, averaging and fair rounding preserve that property.
Conversely while both signs occur the stop word still requests repair.
Thus \(T\le t\) exactly when the continued vector after \(t\) writes
has no positive entry or no negative entry. There are no extra
measurements in the real journal.

List the \(m=30n^2t\) contacts in execution order. Each undirected
edge occurs once per write. A simultaneous batch on disjoint edges
can use either ordering. At contact \(s=(i,j)\) put
\(u_s=(e_i-e_j)/\sqrt2,\ P_s=I-u_su_s^T\). With superscripts
counting contacts, the update is
\[
 X^{s}=P_sX^{s-1}+\xi_s u_s/\sqrt2 ,
\]
where \(\xi_s=0\) for even total and otherwise is conditionally
uniform on \(\{-1,1\}\).

Fix any deterministic real test \(f\) on the homes. Write
\(\mathcal E(f)=\sum_{i\sim j}(f_i-f_j)^2\), with each undirected
edge counted once. Set \(w_m=f,\ w_{s-1}=P_sw_s\). The change in
the reading is exactly
\[
 D(f)=\langle f,X^m-X^0\rangle
 =\langle w_0-f,X^0\rangle
   +\sum_{s=1}^m \xi_s\langle w_s,u_s\rangle/\sqrt2 .
\]
For \(A=\sum_s\langle f,u_s\rangle^2=t\mathcal E(f)/2\) and
\(J=\sum_s\langle w_s,u_s\rangle^2=\|f\|^2-\|w_0\|^2\),
telescoping the **ordered** projections gives
\[
 C=\|f-w_0\|^2+J
   =2\langle f,f-w_0\rangle
   =2\sum_s\langle f,u_s\rangle\langle w_s,u_s\rangle
   \le2\sqrt{AJ}.
\]
Since \(J\le C\), we have \(C\le4A\). No commutation of successive
contact averages is required.

An initial charge has moment generating function
\(1+(2/7)(\cosh z-1)\le\cosh^2(z/2)\le e^{z^2/4}\).
Also \(E[\exp(z\xi_s/\sqrt2)\mid\text{past}]\le e^{z^2/4}\).
Iterate this conditional estimate, then use independence at opening.
For every real \(a\),
\[
 E\exp(aD(f))\le\exp(a^2C/4)
 \le\exp\!\big(a^2t\mathcal E(f)/2\big).
\]
In particular the change is centred with second moment at most
\(t\mathcal E(f)\).

### 2. Disjoint tests and the geometry factor

In one planar parent triangle use integer coordinates along its
two edge directions, \(x,y\ge0,\ x+y\le n\). The triangulation
[bisects every side](../chime/sphere.py). A unit rhombus at \((x,y)\)
has the four vertices obtained by adding \((0,0),(1,0),(0,1),(1,1)\).
Its dividing edge joins the middle two. Thus the two triangles inside
it share one contact. Each of the other four sides contributes one
contact with a neighbouring cell.

For nonnegative integers \(p,q\) with \(p+q\le B-2\), take the block
of cells at \((pH+i,qH+j)\), \(1\le i,j\le H-1\). All vertices
satisfy \(x,y\ge1\), \(x+y\le(p+q+2)H\le n-1\). There is an unused
row or column between blocks, and no shared side across parents.
There are \(B(B-1)/2\) blocks per parent, zero if \(B<2\).
Twenty parents give \(K\) blocks.

On each block give **both** triangles of cell \((i,j)\) the value
\[
 f(i,j)=\frac{\sqrt2}{H}\sin(\pi i/H)\sin(\pi j/H),
\]
and set the test to zero everywhere else. Its squared norm is
\(2(2/H^2)(H/2)^2=1\). The internal dividing edges cost zero.
The whole energy, including the perimeter against zero, is the
four-neighbour square-grid Dirichlet form on the cell values. The
sine product has cell eigenvalue \(4(1-\cos(\pi/H))\). The cell
squared norm is \(1/2\), hence the energy **on the homes** is
\[
 \lambda=2(1-\cos(\pi/H))\le\pi^2/H^2\le1/(28t).
\]
The mutually separated tests \(f_j\) therefore satisfy
\(\mathcal E(\sum_j z_j f_j)=\lambda\|z\|^2\). Only the incidence
graph enters here. The rounded chart's area weights play no role.

### 3. Both signs persist

Assume \(K>0\). The initial readings \(Y_j=\langle f_j,X^0\rangle\)
are independent and symmetric. With \(v=2/7\), \(EY_j^2=v\) and
\[
 EY_j^4=3v^2+(v-3v^2)\sum_i f_j(i)^4\le v .
\]
Consequently \(W_j=(\max(Y_j,0))^2\) has mean \(1/7\) and second
moment at most \(1/7\). The inequality \(e^{-x}\le1-x+x^2/2\)
for \(x\ge0\) gives \(E e^{-W_j/2}\le1-1/14+1/56\). By independence
and Markov's inequality,
\[
 \Pr\!\left(\sum_j W_j\le K/14\right)
 \le e^{K/28}(1-3/56)^K \le e^{-K/56}.
\]
The same estimate holds for the negative parts.

The changes \(D_j=D(f_j)\) need no independence. The preceding
energy inequality gives \(E e^{z\cdot D}\le e^{\|z\|^2/56}\).
Put \(z=\sqrt{14}\,g\) for an independent standard Gaussian vector
of dimension \(K\) and integrate. This yields
\[
 E e^{7\|D\|^2}\le E e^{\|g\|^2/4}=2^{K/2},
 \qquad \Pr(\|D\|^2\ge K/14)\le(2/e)^{K/2}.
\]
If no positive charge remains, every nonnegative test has final
reading at most zero, so \(\|D\|^2\ge\sum_j W_j\). Likewise for
absence of negative charge. The union of the two small-opening events
and the single large-change event proves the bound. For
\(t=o(n^2)\) the block count grows as \(\Theta(n^2/t)\).

## What the constants give

For illustration take \(t=M=\lceil R/(hc_0)\rceil\) from the
[counter bound](COUNTER_BOUND.md). This is the number of updates
needed to reach the maximum count from a uniform opening if every
report is busy. The next active write would use the resulting share.
The table bounds the probability that this **duration** is unavailable,
without assuming busy reports.

| Subdivisions \(n\) | \(t\) | \(H\) | \(K\) | Upper bound on \(\Pr(T\le t)\), rounded up |
|---:|---:|---:|---:|---:|
| 2 | 5 | 38 | 0 | 1 |
| 4 | 9 | 50 | 0 | 1 |
| 4,096 | 8,330 | 1,518 | 20 | 1 |
| 8,192 | 16,659 | 2,146 | 60 | 0.686 |
| 16,384 | 33,317 | 3,035 | 200 | 0.0563 |
| 32,768 | 66,633 | 4,292 | 420 | 0.00111 |
| 65,536 | 133,265 | 6,069 | 900 | \(2.10\times10^{-7}\) |

For \(n=2,4\) the block bound is uninformative. The chance of no
first write is exactly \(2(6/7)^N-(5/7)^N\), about
\(8.82\times10^{-6}\) and \(7.55\times10^{-22}\), respectively.
The four original [Counter records](counter.json) at each level show
12, 10, 16 and 23 active writes at L1, then 20, 30, 41 and 138 at L2.
Each of those eight bookings did supply the requested duration.
The large-\(n\) entries are calculations from the bound. They give
no hand readings, saturation frequencies, or field accuracy at those
ages.
