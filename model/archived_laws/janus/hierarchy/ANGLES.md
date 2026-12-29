# Inferring a direction from three different pairs

[Journal](../JOURNAL.md) · [Rule](../SPEC.md#one-exchange) · [First-page probabilities](../MEASUREMENTS.md#the-full-page)

## What the receiver marks

**2a.** A home issues three signed pages. Each contains two reports
$(x_i,y_i)$ and the neighbour's verdict $w_i=x_i y_i$.
Write $D=1$ if the three ordered pairs are all different and $D=0$
otherwise. A receiver needs only equality of pairs and the request
labels for this measurement. The experiment uses screen home 19's
final book at version 9. Every home receives the same seals. Its
version is a reading of the [supplied modular hand](../SPEC.md#observer-versions).

**Why this bit?** Encode plus by 0 and minus by 1. Keep the parity of
the number of occurrences of each of the four possible pairs. Since
there are three pages, the odd counts pick either one type or three.
In the first case the bitwise XOR of all three pairs identifies the
single odd type. In the second case it identifies the one missing type,
since all four types XOR to zero. Thus the two XOR bits and $D$ recover
the entire parity table. With arbitrary oblique questions all eight
tables are attainable. Two bits alone cannot distinguish them.

## A fair comparison at fixed verdicts

The two possible pairs at any given verdict are opposites. Opposite
poles have equal weight. Reversing a pole flips both signs and leaves
the verdict and the following signed request unchanged. With independent
poles the two sign choices at every slot remain fair even after fixing
the whole verdict word. If the word is constant, only two pair types
are possible and $D=0$.

If the word is mixed, exactly two slots share a verdict. The third slot
has another type in either orientation. Flip the pole of one repeated
slot and that of the single slot. Both aggregate XOR bits stay fixed.
Equality of the two repeated pairs reverses, so $D$ changes. This
pairs every tape with an equally probable tape. Thus $D$ is exactly
fair given any attainable mixed word and both XOR totals.
This distribution uniquely maximizes binary entropy, or equivalently
minimizes relative entropy to the uniform reference. This
conditional fact alone does not select the Janus pole weights under A3.

**Prepared check.** On the 20-home seed 321, replace home 0's opening
by 0. For each request triple, [execute every one of the 1,728 pole
triples](triple.py), including delivery and settlement. The observer
reads 0's three pages from the seal. All homes' final books agree on the seal. Tapes count possibilities. Probabilities sum
the supplied products of [pole weights](../law.py).

| Requests | Different three-page records | Mixed tapes | Tapes with $D=1$ | Exact probability |
| --- | ---: | ---: | ---: | ---: |
| [1, 0, 1](../records/hierarchy/oblique.json) | 64 | 960 | 480 | $(7-\sqrt5)/20$ |
| [0, 0, 0](../records/hierarchy/aligned.json) | 8 | 0 | 0 | 0 |

The [journal example](../JOURNAL.md#comparing-comparisons) uses pole
triples $(0,0,8)$ and $(3,0,11)$. The files encode a pair by twice
the negative indicator of $x$ plus the negative indicator of $y$.
A coefficient pair $[u,v]$ means $(u+v\sqrt5)/64000$ throughout
the exact mass tables.

## Recovering an angle

Put $q_0=p_0$ and $t_i=q_{i-1}\cdot q_i$, with the opening $p_0$
and three fixed requests. By the [successive update](../DIRECT.md),
the signs $c_i=w_{i-1}w_i$ with $w_0=+1$ depend on separate poles
and have means $t_i$. The verdicts are constant precisely when
$c_2=c_3=+1$. The fair comparison gives

$$
\Pr(D=1)=\tfrac12\left(1-\frac{(1+t_2)(1+t_3)}4\right).
$$

For $(a,a,b)$ the second verdict always repeats the first. A change
at the last slot has probability $(1-a\cdot b)/2$. Half those changes
give three different pairs. Hence the mark alone recovers the cosine
$1-4\Pr(D=1)$. The opening drops out. The ordinary last verdict
change also measures this cosine, with less sampling noise. The gain
here is the ability to read it after stripping all sign names.

**Measurement and control.** [Two blocks](angles.py) of 20 homes each
use seed 321 openings. Across the blocks the requests cover all 36
ordered pairs of the six representatives $(0,1,4,5,8,9)$ and four
antipodal controls. For each block all homes share the same enumerated
pole triple. Each triple runs to a complete native settlement. This
correlated preparation exhausts each author's marginal, since received
copies never drive another author's replies. There is no claim of
independent samples across homes. The reader takes the question labels
and the bit $D$ from home 19's book. The exact marginal probabilities
use each author's assigned weights. These are exhaustive computations,
with no sampling error. The arithmetic keeps both integer coefficients.
[Block 0](../records/hierarchy/angles0.json) · [Block 1](../records/hierarchy/angles1.json)

| Questions | $\Pr(D=1)$ | Recovered cosine | Equal weight per tape |
| --- | ---: | ---: | ---: |
| Same | 0 | 1 | 1 |
| Adjacent | $(1-1/\sqrt5)/4$ | $1/\sqrt5$ | $1/3$ |
| Other oblique | $(1+1/\sqrt5)/4$ | $-1/\sqrt5$ | $-1/3$ |
| Opposite | $1/2$ | $-1$ | $-1$ |

The six by six matrix $G$ of recovered cosines is symmetric, has unit
diagonal and satisfies $G^2=2G$ exactly, before comparison with the
chart. Its eigenvalues are 0 or 2. Its trace is 6, hence its rank
is three. This identifies the question directions up to an orthogonal
transformation. The unweighted control has the same sign pattern and
fails the identity. In fact its matrix is $I+(\sqrt5/3)(G-I)$ and
has rank six. The probabilities, beyond the set of possible records,
carry the angular information.

The test recovers the geometry of an installed instrument. A classical
comparison produces it. Neither spatial ranging nor the complex effect
algebra follows from the rank. These are separate
[requirements](../../../candidate_laws/REQUIREMENTS.md).

## What else survives compression?

Let $h=(h_1,h_2,h_3)$ be the occurrence parities of $(+-),(-+),(--)$.
The eight means of $(-1)^{m\cdot h}$ in increasing mask order, low bit
first, are

$$
(1,A,A,C,B,0,0,-B),\qquad
A=\frac{(1+t_1)(1+t_2)(1+t_3)}8,\quad
B=\frac{(1-t_1)(1+t_2)(1+t_3)}8,\quad C=t_1t_3.
$$

A single mixed-sign type has a fair count parity as soon as any
negative verdict occurs. Its mean therefore records the chance of
three positive verdicts, $A$. The type $(--)$ gives $B$ by exchanging
verdicts. The first two parities together read $w_1w_2w_3=c_1c_3$.
The remaining entries follow by pairing the two signs at fixed
verdicts. The [oblique file](../records/hierarchy/oblique.json) gives
$C=1/5$. Independent verdicts with the same three marginal means
would give $1/125$.

For $A+B>0$, $t_1\ne0$ and $t_3\ne-1$ these means recover
$t_1=(A-B)/(A+B)$, $t_3=C/t_1$ and $t_2=4(A+B)/(1+t_3)-1$.
A uniform hidden opening instead gives $A=B$, $C=0$. Exchanging
$t_2,t_3$ then leaves this distribution unchanged. The repeated
request resolves the ambiguity by fixing $t_2=1$.
