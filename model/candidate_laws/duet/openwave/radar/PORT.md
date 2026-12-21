# A strict direction contrast at every deadline

**On the one-spare preparation, a departure from 13 to 14 rather
than 12 increases the chance of a return to 0 via 1 at every
positive deadline.** The timing marginal is identical. See the
[observer protocol and counts](CONE.md), [finite computation](cone.py),
[values](cone.json) and [proof of positivity](Port.lean).

## 1 · Remove the ordinary waiting periods

The [earlier stay law](RESPONSE.md) used only load and face marks.
Now include the reserve questions. Let $p=\exp[(\sqrt5-3)/32]$
and $q=p\exp[-1/32]$ be ready chances at six and seven halves on
the upper block. Equal loads make all turns local and all faces
stay stable. The unique funded home can pay each neighbour with
the same lottery weight $2pq$ out of 1200. Each next direction
is uniform. All stays end almost surely. Connectedness then gives
an eventual return with probability one.

For sender 0 while the holder is at $i\ne0$, divide weights by
$2pq$. All 0's ready marks have weight $s=165/(2q)$. For all
questions use $s=165/(2pq)$ instead. The only overlap with a move
is a payment into 0. Thus, excluding the receipt, the weight of
a mark is $c_i=s-1_{i\sim0}$. There are three possible moves
of weight one each. Other events do not change these rates.
The generating function for the count of marks before the next
payment, jointly with one given destination, is therefore

$$
 [3+c_i(1-z)]^{-1}.
$$

Use the [forced contacts](FORCED.md) as a separate input. Delete
0 from their adjacency, calling the result $M$, and put
$C=\operatorname{diag}(c_i)$. For a specified returning neighbour
$h$, the vector of generating functions from the 19 other homes is

$$
 V(z)=(3I-M+(1-z)C)^{-1}e_h .
$$

The [calculation](cone.py) uses two copies of the 19 homes to separate
returns avoiding 13 from those after a visit. On the first departure
from 13 send all three units of weight to the specified neighbour
in the second copy. This conditions on that one fresh answer. All
subsequent choices are free. Start with weight 1/3 on each neighbour
of 0 in the first copy. Retaining the three possible return ports
in each copy gives six output columns. The coefficients are obtained
by beginning with the solution at zero and iterating the product
of that inverse matrix and the doubled $C$. Sum indices $0$ through
$d-1$ for a deadline of $d$ marks including receipt.

## 2a · Why the sign holds for all deadlines

Compare the probabilities of returning through 1 and through 4
with exactly $n$ marks strictly before receipt. Write $b_i(n)$ for
their difference from $i$. The reflection in [the receipt](cone.json)
fixes 0, 6, 11 and 13, exchanges 1 with 4 and 14 with 12.
Thus the difference vanishes on the fixed homes and changes sign
under reflection. Use the half

$$
 H=\{1,2,5,9,15,19,10,14\}.
$$

Any edge to the opposite half goes to the reflected counterpart.
Write $m_i=1$ when such an edge exists, zero otherwise. The
first-step equations reduce to

$$
 (3+c_i+m_i)b_i(n)
 =1_{i=1,n=0}+c_i b_i(n-1)
 +\sum_{k\sim i,\,k\in H} b_k(n),\qquad b_i(-1)=0.
$$

After division the same-index continuation is nonnegative with
row sum strictly less than one. A negative minimum is impossible
at $n=0$ and then by induction at every $n$. At 1 the source gives
strict positivity at zero. The path $14,19,5,1$ carries it to 14.
The positive coefficient of the previous index preserves that sign
at every count.

Reflection turns the 14 versus 12 comparison for port 1 into
$b_{14}$. Multiply its series by the common distribution of marks
through the first departure at 13, counting only trips that reach
it before returning. This distribution has strictly positive mass
at zero, for example along the path $0,1,2,9,18,13$ with no
other questions. The convolution is strictly positive at each
index. Returns avoiding 13 cancel. The [Lean proof](Port.lean)
checks this implication from the reduced equations, positive
path and prefix conditions. The graph and lottery provide those
premises as above.

For an independent size check let $D=(3I-M+C)^{-1}$. The chance
of reaching 13 before returning with zero intervening marks is
$\sum_{i\sim0}D_{i,13}/(3D_{13,13})$ by first hitting 13 in
the resolvent. Multiply by $3/(3+s)$ to leave it with no mark
and then by $D_{14,1}-D_{12,1}$. At 128-bit ball precision both
first-mark contrasts lie between $10^{-17}$ and $2\,10^{-17}$.
The scaled values in [the table](cone.json) have errors below
$10^{-11}$ after multiplication by $10^{17}$. Later finite
deadlines use ordinary numerical linear algebra. The positivity
argument is independent of numerical precision.

## 2a · The unlimited comparison from the work operator

At $z=1$ the generating function becomes the grounded inverse
of the [same Laplacian](VISITS.md) used for the mean signed bills.
For $L=3I-A$ on all 20 homes, set $R_{ij}=(e_i-e_j)^T L^+
(e_i-e_j)$. The inverse is on the mean-zero subspace. Distances
0 through 5 give $(0,19,27,32,34,35)/30$. The probability from
$j$ of first returning to 0 via $h$ is

$$
 (R_{j0}+R_{h0}-R_{jh})/2 .
$$

The checker verifies zero boundary value and the difference
equation at every other site for every sender and port. Grounding
0 and injecting one unit at 13 gives potential $R_{13,0}$ there.
Divide by this value to obtain the hitting probability before 0.
The intake of one unit at 0 then makes the average of the three
neighbour values $1/(3R_{13,0})=2/7$.

After leaving 13 for 14 or 12 the port-1 probabilities are $7/20$
or $3/10$. The initial departure is uniform. Returns missing 13
contribute $5/21$ to each port by rotation. Hence the per-launch
answers are $71/210$ and $34/105$. This calculation joins two
comparisons on the same graph. The six-route work experiment
and this one-spare clock experiment have different preparations.
No field strength, common travel speed or gravitational constant
has been calibrated by that agreement.

~~~sh
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/radar/Port.lean
~~~
