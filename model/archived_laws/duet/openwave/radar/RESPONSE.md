# The same mean return can hide a different clock law

**One observer can tell two timing laws apart without seeing the path.**
Of 512 circuits, nine returned before the sender's first ready load
or face reading. Duet predicts 6.11 in expectation. A comparison with
two successive stages per stop predicts .81. Both have the same
mean duration, destinations and static visit probabilities.

[Executable](response.py) · [Numerical results](response.json) ·
[Same four streams](PAIRED.md) · [Spatial reconstruction](VISITS.md)

## 2a · The emitter's measurement

At each of 0, 13, 5 and 19, start separately with one extra half.
Use every first return after departure. Record $T$, the sender's
ready answers on **all** load and face questions while the half
is away. The sender can read this without the relays. Retain zero.
For a second comparison learn only the number $n$ of intermediate
stays by matching the payments. A direct excursion has $n=1$.
Neither reading assigns a duration to a proposal.

At every position away from the start a counted answer has weight
$153p$ and a departure in any direction has total weight $6pq$ in
the [same lottery units](PAIRED.md). These are disjoint events,
including on questions the sender shares with the holder. Other
outcomes preserve both rates. Each next direction is uniform among
three neighbours, independently of the waiting count. The generating
function for the count on one stay and its mean are

$$
 g(z)=(1+a(1-z))^{-1},\qquad a=153/(6q)=26.945096\ldots .
$$

At fixed $n$, the total has generating function $g^n$.
The comparison assigns two independent geometric counts of mean
$a/2$ per stay, so $g_2(z)=(1+a(1-z)/2)^{-2}$. This is a changed
time distribution on the same walks. It permits an additional
quadratic term in the inverse response without changing its first
derivative at one.

The timing comparison was specified after the [pooled clock
check](PAIRED.md), before reading the individual return histogram
or first-visit scores. It reuses the same samples. With 10,116 stays
and 270,927 sender marks the natural log likelihood ratio for the
one-stage law against two stages was **86.90** given the stay counts.
The selected threshold was $\log 100$. A follow-up that hides all
stay counts gives **26.29** for the same 512 observations. The
numbers are separate scores for two specified simple models. They
must not be added.

## 1 · Sum over the hidden paths

Take $K$ to be the uniform transition matrix of the contacts, $s$
the sender and $I$ the other 19 homes. Write $b=K_{sI}$, $c=K_{Is}$
and $M=K_{II}$. The first transfer starts the clock, and the last
payment closes the last stay. Summing all paths gives

$$
 F(z)=E[z^T]=b\,[g(z)^{-1}\mathbf I-M]^{-1}c .
$$

For the exact count likelihood put $D=((1+a)\mathbf I-M)^{-1}$.
The coefficient at $t$ is $b(aD)^tDc$. For two stages use the
same formula with $a/2$ and the substitutions

$$
 M\mapsto\begin{pmatrix}0&\mathbf I\\ M&0\end{pmatrix},\quad
 b\mapsto(b,0),\quad c\mapsto(0,c)^T
$$

where the last expression stacks the zero and exit columns.
Both means are $19a$. Short returns get more weight at smaller $z$.

| $z$ | Observed mean | One stage | Model standard error | Two stages |
|---|---:|---:|---:|---:|
| $1-3/a$ | .08428 | .08463 | .00918 | .05366 |
| $1-1/(3a)$ | .29445 | .31008 | .01585 | .29964 |

The first setting gives $g=1/4$, the second $3/4$. The model
variance per return is $F(z^2)-F(z)^2$. In this independent-stay
class $F$ is strictly increasing in $g$ since all path coefficients
are nonnegative and a direct return has positive probability.
The exact return function identifies the one-stay response on this
clock. Delays correlated with direction or history are outside that
identification.

## A link to the measured static response

On the same returns ask whether target $j$ was visited before closure.
Let $D_j$ denote the mean of $z^T$ times this bit and $A_j=F-D_j$.
Deleting $j$ from the interior computes the avoid score $A_j$.
The older [arrival calculation](../calorimeter/CHART.md) uses a
different clock, read by the holders. A particular pairing of the
discounts connects the two.

Put $G=(\mathbf I-gK)^{-1}$. First-return renewal at $s$ gives
$G_{ss}=1/(1-gF)$. Deleting $j$ gives diagonal
$G_{ss}-G_{sj}^2/G_{jj}=1/(1-gA_j)$. Here symmetry and equal diagonal
entries give the positive first-arrival factor

$$
 H_{sj}=G_{sj}/G_{ss}=\sqrt{gD_j/(1-gA_j)}.
$$

At $g=3/4$ the exact results, with the measured contact shells
supplied, give $H=(258,80,31,13,8,6)/258$ by distance. The matrix
with these entries has row sum $132/43$ and satisfies
$(132/43)H^{-1}-\mathbf I=L$ for the contact Laplacian $L=3(\mathbf I-K)$.
Thus the probabilities in expectation recover the operator of the
[static work comparison](../energy_clock/PROFILE.md). The factor
$g$ was fixed from the timing rule, with no electric data in it.

| Shell | Measured $D_j$ averaged over the shell | Predicted | Model standard error |
|---|---:|---:|---:|
| 1 | .10231 | .10885 | .00537 |
| 2 | .01523 | .01499 | .00149 |
| 3 | .002602 | .002605 | .000450 |
| 4 | .001068 | .000985 | .000262 |
| 5 | .000203 | .000554 | .000249 |

Each return contributes one fraction of a shell visited. Within a
return, use inclusion and exclusion of two targets at $z^2$ to compute
the second moment, retaining correlations. The raw inversion on 512
reports gives a negative transition estimate of −.0205 at the antipode.
No stochastic matrix can take that value. The exact identity uses
expectations. A [different finite proof](FORCED.md) reconstructs
the contacts without the shells.

**OW-20, 21, 27, 29 and 30.** The time law supplies a diffusing
neutral signal and a static response under the stated preparations.
It measures no transverse polarization, proper speed, gravitational
delay or massive wave dispersion. The comparison of two waiting laws
cannot exclude waves in other records. The [earlier mode
test](../DISPERSION.md) explains why a probability of occupation
need not be a field amplitude.
