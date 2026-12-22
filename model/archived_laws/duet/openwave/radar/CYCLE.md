# Can one hand cycle the three native axes?

**No finite history of an intact hand can cycle its three polarization
axes exactly.** If accepted histories approximate such a cycle on the
**whole five-level hand** with fidelity approaching one, their combined
probability per release must approach zero. The result allows a different
selection rule at every precision. It is compatible with the
[closure of normalized responses](RESTORE.md).

[Calculation](cycle.py) · [Detector tables](../frames/AXES.md)
· [Finite words](../TURN_WORDS.md) · [Phase bound](../PHASE_LIMIT.md)

## 2a · The target from the detectors

At home 0 the three partners 6, 1 and 4 correspond to ports 0, 1 and 5.
Require the action sending the first hold to the second by conjugation,
the second to the third, and the third to the first. The cyclic coordinate
map $(x,y,z)\mapsto(y,z,x)$ does this on both
[port triples](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py). It is a proper turn of order
three. The question concerns a rotation of these internal responses.

Use the [upper-hand experiment](../frames/AXES.md) at home 0. Start
a double at 0 and a vacancy at 13. All hands are $e_4$, all reserves
8.5 and edges blank. Choose each column by holding twice on one of
0's contacts and each row by holding three times on one. Insert the
test between them. Bring the opposite sign along 13→12→11→16→6
and cancel at 0–6. Use the approved settings and the same tag
selection as in that experiment. The reader at 6 reports phase tag
4 or its complement. These are conditional probabilities on specified
local records.

Let $B$ be the unmodified table of $2P(4)-1$. Inserting one hold gives
a table $B_i$ and hence the polarization action $H_i=B_i B^{-1}$.
The three axes are independent. The checker finds the unique
determinant-one solution $C$ of $CH_i=H_{i+1}C$ with cyclic indices.
This inversion is in the analysis. The predicted table for the target
is $CB$. For any word with measured action $R$, its projective
overlap with the target is

$$
s=\frac{1+\operatorname{tr}(C^{-1}R)}{4}
 =\frac{|\operatorname{tr}(V^\dagger v)|^2}{4}.
$$

Here $V,v$ are doublet unitaries inducing $C,R$. The identity follows
by splitting conjugation on two-by-two matrices into the fixed scalar
and the three polarization coordinates. It holds in the measured basis.

### A short comparison

The checker regenerates $B$ and the three $B_i$ and compares them with
the [archived probabilities](../frames/survey.json). Allowing either
sense of each pulse at every step gives an upper bound for histories
with a prescribed number of ready ticks. The numerical maxima over
words of **at most** the stated length are

| Length | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Overlap | .25000 | .27564 | .37355 | .42996 | .56625 | .63681 | .78511 | .85457 |

There are 93,750 length-seven words after removing immediate inverse
pairs. A second calculation uses the original doublet basis with
$V=(I+i(\sigma_x+\sigma_y+\sigma_z))/2$ and verifies the same maxima.

For the double held at 0 only positive holds are available. Among
such words through length seven, partners **6, 6, 6, 6, 4, 4, 4**
attain the best numerical overlap .359880. The checker runs this
word in all nine native detector comparisons. Using partner 6
for both preparation and analysis, tag 4 at cancellation has
probability **.219153** against **.746086** for the target. One
specified order of all offers and earlier replies through terminal
approval has probability between $2.35\,10^{-40}$ and
$3.52\,10^{-40}$ across the nine cells. These are calculated
branches. The sweep uses floating point. The next arguments are exact.

## 1 · Why every finite word misses

Track the same hand on a signed carrier before any destructive read.
Fix the other product inputs and refine a history down to the settings,
replies and work and phase labels. Follow the hand through each swap.
As in [the carried-hand proof](../CARRIED_CURRENT.md), its branch
operator is $K_T\oplus z v$ on triplet T and doublet D. In D all
filters and the link are scalar. The remaining $v$ consists of one
of the three pulses or its inverse on each actual turn. It has at
most one letter per ready answer of the current holder.

Write $U_i$ for those three doublet pulses. The
[finite-word proof](../TURN_WORDS.md) shows that no nonempty reduced
word is scalar. Reduction combines adjacent powers of each letter
modulo twelve and deletes identities. Thus every scalar word has
zero total exponent on **each** of the three letters modulo twelve.
The checker repeats the small residue matrix checks of that proof.

If a finite history took even one $U_i$ by conjugation to another
$U_j$, up to a scalar, then $v U_i v^{-1}U_j^{-1}$ would be scalar.
Its counters are $+1$ on $i$ and $-1$ on $j$. This is impossible
for $i\ne j$. Reversing the target pulse also fails, with counters
$+1,+1$. This obstruction works already on D where ordinary
readiness filtering does not distort a polarization.

## 1 · The cost of approaching the cycle on the full hand

Take any target block unitary $W=W_T\oplus V$ with the stated
cycle on D. Its overall phase and relative block phase are arbitrary.
Use a fixed comparison frame throughout. A trial may use classical
records to choose when to accept or stop. Allow any set of disjoint
accepted histories, each returning the intact hand before a sharp
read. There is no coherent addition of distinct classical histories,
external correcting gate or separate encoded copy. An actual correction
on that hand counts as part of the trial.

For an accepted fine history $b$ include all its probability factors
in $K_b$. Put $p_b=\|K_b\|_F^2/5$ and $p=\sum_b p_b$. This is
the success probability on the uniform mixture of the five basis
inputs. The fidelity of the normalized successful process with the
target, for $p>0$, is

$$
F=\frac{\sum_b|\operatorname{tr}(W^\dagger K_b)|^2}{25p}.
$$

This compares the **linear** maps, including coherence across the two
blocks. In principle the [full detector tables](../CURRENT.md) can
test such maps with a calibrated input and output frame. A test only
on D need not preserve this coherence.

**Few ticks.** For any fixed $N\ge1$, define
$\eta_N=\frac25(1-\max_{|v|<N}s(v))>0$ by the finite obstruction.
For a branch with fewer than $N$ ready ticks,
$K_b$ lies in the linear space of arbitrary triplet matrices
plus the line spanned by its doublet word $v$. The squared norm
of the orthogonal projection of $W$ on this space is $3+2s(v)$.
Cauchy–Schwarz bounds the individual fidelity by $1-\eta_N$.
Consequently the total probability of these short accepted histories
is at most $p(1-F)/\eta_N$.

**Many ticks.** Let $u_b,v_b$ now denote the square roots of the
probabilities of branch $b$ on the uniform T and D inputs. Thus
$u_b=\|K_{b,T}\|_F/\sqrt3$, $v_b=\|K_{b,D}\|_F/\sqrt2$.
The [ready-tick bound](../PHASE_LIMIT.md) gives

$$
\sum_{b:\ \text{at least }N\text{ ticks}} u_b v_b \le a^N,
\qquad
a=\frac{2\sqrt r}{1+r}=.99872302346,\quad
r=\exp((1-\gamma)\beta).
$$

Indeed after each common past the T ready probability is at most
$r$ times that for D, also for mixed inputs. The bound charges
a factor $a$ only for ready replies. It includes waits and all other
records. Descendants of the prefix at the $N$th tick have total
overlap at most that of the prefix by Cauchy–Schwarz.

To relate overlap to success, put
$E_b=\|K_b-\lambda_b W\|_F^2$ with
$\lambda_b=\operatorname{tr}(W^\dagger K_b)/5$.
Then $\sum E_b=5p(1-F)$. The reverse triangle inequality on each
block bounds $3(u_b-|\lambda_b|)^2+2(v_b-|\lambda_b|)^2$ by $E_b$.
Hence $(u_b-v_b)^2\le5E_b/6$. Also
$(3u_b-2v_b)^2\le15p_b$ since $5p_b=3u_b^2+2v_b^2$.
Using $5(p_b-u_bv_b)=(u_b-v_b)(3u_b-2v_b)$ and applying
Cauchy–Schwarz to the sum yields

$$
\sum_b|p_b-u_bv_b|\le p\sqrt{5(1-F)/2}.
$$

All sums allow countably many accepted words by finite truncation.
Combining short and long histories gives

$$
\boxed{p\left(1-\sqrt{5(1-F)/2}-\frac{1-F}{\eta_N}\right)\le a^N.}
$$

For instance the seven-pulse numerical sweep gives
$\eta_8\simeq.05817$, hence an illustrative upper bound of .99142
on $p$ at $F\ge.999999$. For the exact limit, first hold $N$ fixed
and take $F\to1$. The upper limit of $p$ is at most $a^N$ for every
$N$, and is therefore zero. Success on any input also tends to zero
since it is bounded by $5p$.

### An explicit gap independent of the sweep

In the [original port basis](../TURN_WORDS.md) write
$g=(1-\sqrt5)/2$ and $d=\sqrt{1+g^2}$. The real polarization
rotations have entries in $K=\mathbb Q(d,\sqrt3)$ of degree $m\le8$
since $d^4-5d^2+5=0$ and $g=d^2-2$. Each axis has an integral
numerator over $d$. Rodrigues' formula with cosine $\sqrt3/2$ and
sine $\pm1/2$ shows that $2d^2$ times each rotation has algebraic
integer entries. Every field embedding still gives a real rotation.
The target is a coordinate permutation in this basis.

For a length-$L$ word the number
$4(2d^2)^L(1-s)$ is therefore a nonzero algebraic integer.
All conjugates of $1-s$ lie in $[0,1]$. Its scaled norm has absolute
value at least one, and the norm of $2d^2=5-\sqrt5$ is $20^{m/2}$.
Consequently
$1-s\ge4^{-m}20^{-mL/2}\ge4^{-8}20^{-4L}$.
This deliberately loose bound gives a positive $\eta_N$ at every
finite cutoff without resolving the best word numerically.

## Corollary for every target at fixed budget

Keep the same intact-hand assumptions and require **at least one
question to the tracked hand on each accepted history**. On a fixed
finite budget, success tends to zero as full-hand process fidelity
approaches one for **any** unitary target. The target may even change
with the requested precision. The extra condition excludes accepting
an untouched identity.

The [Duet accounting rule](../../candidate.py#L110) conserves the
integer budget in half units
$$
E_2=\sum_h 2Q_h+2\sum_h(\ell_h-1)^2+2\sum_j e_j^2 .
$$
All twenty reserves satisfy $2Q_h\ge6$. Hence $2Q_h\le E_2-114$ and
each integer edge satisfies $2e_j^2\le E_2-120$. Turn settings, incoming
prices and link phases on any hand question therefore have only finitely
many values. On the upper-hand example above $E_2=344$ gives
$Q_{\max}=115$.

Now count **all** questions to the incoming holder, waits included.
Fit no time to this count. The D ready probability is
$d\ge d_{\min}=\exp[\beta(\gamma-Q_{\max})]>0$ and the T probability
$t\le rd$ after every common past. On this question the sum of the
two geometric means of the reply probabilities satisfies
$$
\sqrt{td}+\sqrt{(1-t)(1-d)}
\le 1-\tfrac12(\sqrt d-\sqrt t)^2
\le c=1-\tfrac12 d_{\min}(1-\sqrt r)^2<1 .
$$
The first bound drops the analogous squared difference for waits.
Thus the long-history overlap bound above holds with $c^N$ at
$N$ holder questions. In the example $c\simeq.999998918$.

For $N\ge2$ let $K$ range over the nonzero branches with one to
$N-1$ such questions. Up to scalar factors there are finitely many
operators. Intervening records away from the hand can change its
later settings within the finite list or multiply the branch by a
scalar. The [determinant obstruction](../CENTRAL.md#can-a-finite-history-undo-the-filtering)
excludes every scalar multiple of a unitary on a nonempty word.
Consequently
$$
\eta'_N=1-\max_K
  \frac{(\sum_i s_i(K))^2}{5\sum_i s_i(K)^2}>0
$$
where $s_i$ are singular values. Indeed the numerator bounds
$|\operatorname{tr}(W^\dagger K)|^2$ for every unitary $W$ by
singular value decomposition. Equality in the bound by the denominator
requires all five singular values equal.

The same probability argument applies with these constants. Even
if $W$ mixes blocks, its **input columns** in T and D have Frobenius
norms $\sqrt3$ and $\sqrt2$. Splitting the squared error by those
columns gives the same estimates. Thus
$$
p\left(1-\sqrt{5(1-F)/2}-(1-F)/\eta'_N\right)\le c^N .
$$
The order of limits is unchanged. The fixed budget matters. For
example, if the reserve is allowed to increase without bound, a
single wait approaches the identity with probability approaching
one. The earlier result for a cycle uses the ready count alone and
needs no uniform upper bound on prices.

## 2b · Scope

The upper-only comparison tests the turn, and the full-hand bound
limits preserving the reference needed to read a relative phase.
Neither identifies these internal axes with spatial rotations. The
bound concerns probability per release of one unknown hand. It
leaves open repeated preparations, encodings across several hands
and the use of a limiting response inferred from conditional records.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.cycle
~~~
