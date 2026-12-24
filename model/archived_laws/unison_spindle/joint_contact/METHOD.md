# Can a shared opening hide complete extra turns?

These are the bounds for [the joint contact test](PLAN.md)
and [the test with separate angles](LOCAL_PLAN.md).
Each is a test of a specified instrument. The final law
has not been found.

## 1 · What is in the first comparison?

At each active opening in Unison Spindle the hand turns
before any comparison. On the triplet let $A=nn^\dagger$
project on the invariant axis and $B=I-A$. The doublet
has one common phase. Write $x$ for the angle on $B$ and
$y$ for the angle on the doublet. The free generator is
$G(x,y)=xB\oplus yI$. Let $H=P\oplus(-Q)$ come from the
[first local port](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py). Its measured
angle $z$ is the opening difference divided by $\sqrt{12}$,
positive in the lower home's convention for a positive
difference. Reverse its sign at the other end.

The [separate construction](run.mjs) replaces just this
home's first two factors in each active report,

$$
 e^{izH} e^{-iG(x,y)}\quad\longrightarrow\quad e^{i(zH-G(x,y))}.
$$

It takes the same two angles as Spindle for execution.
The combined operation uses the Collider eigensolver on
both invariant blocks. The inherited repair code applies
the first pulse. The instrument first cancels that factor
on the left of the combined operation. Since the hand
cannot leave the home before its first appointment, their
product is the desired matrix before the carry. The
comparator, link initialization, subsequent pulses, link
drift, writes, reads, resets, delivery and seals stay in
force. The hand never feeds back into the transactions
or field. Consequently the matched field records must
agree through consent. A byte difference there would
invalidate the comparison.

A reader with the two delivered histories follows a
reset or preparation through this one active report. Let
$s$ be the reset vector and $t$ the analyser covector
multiplied by all later operations, including any carry
on the first pulse. Every exchange gives a trigger at
both ends. The signs in this test each have a fresh
start. The transfer matrices in $t$ come from the
measured contrasts, port addresses and transfers. No seed
or simulation checkpoint enters the forecast.

## 2a · The response to a joint turn

For port 1 the triplet drive commutes with $B$. For
ports 0 and 5, $n^\dagger Pn=2/5$. Let
$v=(Pn-0.4n)/\sqrt{0.24}$. In the orthonormal pair
$(n,v)$ the generator $zP-xB$ has matrix

$$
\begin{pmatrix}
0.4z & \sqrt{0.24}z\\
\sqrt{0.24}z & 0.6z-x
\end{pmatrix}.
$$

Write $h=x-0.2z$, $k=\sqrt{0.96}z$ and $d=\sqrt{h^2+k^2}$.
Twice the traceless part squares to $d^2 I$.
On this pair write $a,b,e$ for the contractions of
$t$ and $s$ through the two diagonal units and the
sum of the two off-diagonal units. Write $m$ for the
contraction on the remaining triplet direction. Then

$$
T(x)=m e^{-ix}+e^{i(z-x)/2}\left[
(a+b)\cos(d/2)+i\{h(a-b)+ke\}\sin(d/2)/d\right].
$$

The limiting sine quotient at zero is $1/2$. Add the
doublet amplitude $c e^{-iy}$ where $c$ includes the
measured drive on the doublet. The plus probability is
$p=|T(x)+c e^{-iy}|^2$. The [reader](response.py) uses
this formula. The [audit](audit.py) starts at preparation,
uses the other endpoint's words and another schedule,
diagonalizes the full generator, applies it at the
actual contact and reconstructs every sign probability
through the observation window. The independent random
draw check runs only after the selection. It checks all
hands, including those outside the one-opening sample.

### A bound for arbitrarily large angles

Keep the diagonal part $D=APA+BPB$ of $P$. Since $B$
is a projector, $K=BPA-APB$ satisfies
$[B,K]=P-D$ and $\|K\|=\sqrt{0.24}$ for the two mixing
ports. Both sides vanish for port 1. Put $M=zP-xB$,
$N=zD-xB$ and compare the two exponentials. Differentiate
$e^{i(1-u)M}e^{iuN}$ on $0\le u\le1$. The difference of
the exponentials has norm $|z|$ times the norm of the
integral with $P-D$ inserted between the same factors.

Use $MK-KN=z(PK-KD)-x(P-D)$. The integral with $MK-KN$
comes from differentiating the same product with $K$
inserted. Its norm is at most $2\|K\|$. Subtract $I/2$
from both $P$ and $D$ in $PK-KD$ to obtain norm at most
$\|K\|$. Thus

$$
\|e^{iM}-e^{iN}\|\le |z|\sqrt{0.24}(2+|z|)/|x|.
$$

Both triplet projections of the preparation and analyser
have norm $1/\sqrt2$ and the later operations preserve
the blocks. The change in amplitude is at most half this
bound. Squaring changes the probability by at most the
displayed bound. This estimate covers both signs of $x$.

### Covering all common angles

The diagonal approximation and the two separated orders
all give amplitudes of the form $a'+b'e^{-ix}+c'e^{-iy}$.
Their probabilities lie in an affine space with six real
directions, from the three cross terms. For $|x|\ge64$
enlarge the diagonal model by the error above. At finite
fixed $x$ allow the constant and two $y$ directions in
$|T(x)+ce^{-iy}|^2$.

Let $r$ be the frozen joint forecast vector. The
[calculation](bounds.py) projects it onto the competing
affine space and normalizes the residual to get a vector
$w$ of norm at most one. For each phase pair the observed
vector of indicators $O$ has conditional mean $p$.
For independent draws, Hoeffding gives
$\Pr(w\cdot(O-p)>u)\le e^{-2u^2}$. Maximize $w\cdot p$
by adding the absolute values of its complex coefficients
to the constant and adding the weighted error allowances.
This also covers mixtures of the common phase pairs with
the same mixing distribution at every reading.

For a finite interval choose $w$ at its midpoint.
At either endpoint the upper support over $y$ comes from
one complex coefficient. Throughout the interval the
second derivative of each probability in $x$ has magnitude
at most one. To see this, subtract a common scalar phase
so the coefficient of $x$ in the full generator has norm
$1/2$. The first and second derivatives of the exponential
are integrals with one and two such insertions between
unitaries. Their norms are at most $1/2$ and $1/4$.
Differentiating the squared amplitude gives the bound.
Add the squared width divided by eight times $\|w\|_1$
to the larger endpoint support. This covers the entire
interval by the error bound for linear interpolation.

Each fixed true $x$ lies on one predetermined sequence
of at most six nested cells, regardless of which others
survive. Excluding that $x$ requires a false rejection on
its own sequence. A union bound over the six tests suffices
for coverage of the true value. This does not give a
simultaneous guarantee for all possible true values in
different experiments. A retained cell can contain values
that fail other tests. The reported intervals are outer
bounds. Forecast checks use $2e^{-2u^2}$ for two sides.
All scores allow $10^{-7}$ probability error per sign.

### Letting every sign choose both angles

Use the [local bounds](local.py) for the claim that
every $|x|$ reaches at least $R$. Give an uninformative
interval $[0,1]$ to $|z|\ge5R$. Otherwise $h$ has
the sign of $x$. Put

$$
u=\frac{\operatorname{sign}(h)}{d+|h|},
\qquad -\frac{1}{2(R+0.2z)}\le u\le\frac{1}{2(R-0.2z)} .
$$

Write $s'=ku$. The two orthogonal eigenvectors in the
mixing plane are proportional to $(1,s')$ and $(-s',1)$.
Their contractions are $a'=(a+s'e+s'^2 b)/(1+s'^2)$ and
$b'=a+b-a'$. The eigenvalue on the second vector, relative
to the unmixed phase $-x$, is $0.6z-0.48z^2u$. Group this
vector with the remaining triplet direction. Thus the
three contributing lengths are

$$
 |a'|,\quad |b'e^{i(0.6z-0.48z^2u)}+m|,\quad |c|.
$$

At the commuting port use $z=0$ here and include the
ordinary measured pulse in $m$. Letting the phases vary
freely gives the interval of lengths from the triangle
inequality, from the positive part of twice the largest
length minus the total up to the total. The variation
of either endpoint is at most the sum of the variations
of the three lengths. Differentiating $a'$ in $u$ bounds
its speed by $|k|(|e|+|b-a|)$. For the second length,
move the exponential to $m$ with the opposite sign before
differentiating. This adds at most $0.48z^2|m|$ to the
same speed bound. Enlarge each of 32 midpoint intervals
by half its cell width times the summed speed bound,
take the outer interval, then square. This covers the
whole unbounded rate family.

For each sign let $q$ be the nearest allowed probability
to the frozen $r$. Under a true probability $p$ in
the allowed band the expected likelihood ratio is
$p r/q+(1-p)(1-r)/(1-q)\le1$. This affine function
equals one at $q$ and decreases into the band. Skip
terms with $q=r$. The product has expectation at most
one. Test in decreasing order of $R$ and stop excluding
at the first failed test. The hypotheses weaken in this
order. If any true hypothesis is rejected then the
first true hypothesis was rejected, so risk 0.001 per
sequence suffices. This argument requires the conditional
sign law used in the test. A hidden common error changing
that law could invalidate the conclusion.

The [independent check](audit.py) rotates normalized
vectors directly, reassembles the likelihood from the
two possible outcomes and checks all five scores for
each sample and arm within $10^{-7}$ in log units.

### How many hands must move within one turn?

The [additional Level 2 test](WINDOW_PLAN.md) allows a
different alternative on every sign. Cover slow motion
through $|x|\le1/16$ in 32 pieces. With $y=\rho x$,
the spectral width of the coefficient of $x$ is $\rho$.
The interpolation bound above therefore has an extra
factor $\rho^2$. With arbitrary $y$, centre $B$ by
subtracting half the triplet identity. The speed of
$|T(x)|$ is at most $1/4$ since the generator has norm
$1/2$ and both triplet vectors have norm $1/\sqrt2$.
Enlarge the two extreme lengths at the midpoint by
one eighth of the width, truncate below at zero and
square. Keep the outer interval over all pieces and
the entire fast band starting at $2\pi$. This permits
even randomized choices between slow and fast.

For the realized readings, write $L$ for the sum of
the log ratios and $L_0$ for the sum on just the signs
whose true rotations satisfy the proposed alternatives.
Conditional on the settings and fixed rotations the
likelihood argument above gives $L_0\le\log(2000)$
except with probability at most 0.0005. On this same
event, the other signs must supply at least
$L-\log(2000)$. Cover that excess with the largest
positive contributions first. This gives a lower
bound on how many signs fall outside the alternatives.
Repeat after grouping **positive** contributions by
starting address or by preparation. Each group can
supply at most that total, even if some signs in it
satisfy the alternatives. All three lower bounds use
the same event for $L_0$. An address is local to its
settlement. Counting its label only once across the
panel gives a conservative count of distinct labels,
without identifying homes on different spheres.

[Finite algebra](Contact.lean) checks the mixing identities,
the commutator rearrangement, the likelihood identity,
the Fibonacci residual below and two scalar inequalities.
The continuous estimates, numerical implementation and
coverage arguments are separate.

## 2b · What ambiguity survives?

An upper bound here belongs to the single exponential and
calibrated port settings. For $N$ equal alternating pieces
the triplet evolution at $x+2\pi N$ is identical to that
at $x$. The doublet phase can stay fixed in this test.
For Hermitian $J,L$ the error of one split
step of size $t$ is at most $t^2\|[J,L]\|/2$. Differentiate
$e^{i(1-s)t(J+L)}e^{istJ}e^{istL}$ and bound the inner
commutator by integrating the conjugation of $L$ through
the angle $st$. The remaining integral is $\int_0^1 s\,ds$.
Sum over steps by unitarity. With the present generators
the probability change for a one-opening sign is at most

$$
\frac{|xz|\,\|[P,B]\|}{2N}.
$$

Thus any finite collection of these signs can be imitated
to arbitrary accuracy by an increasingly fine split with
extra turns. Agreement with the joint forecast cannot
prove the generator class. This calculation uses supplied
operations. It does not show that the extra turns occur.

### Keeping both frequencies tied

The same ambiguity survives the **fixed** Spindle frequency
ratio, even if receivers keep every active sign through
report 47. This is a calculation on the operations. Start
at the executed angles $x=\pi/6$ and $y=\rho x$, where
$\rho=\varphi^2$ and $\varphi=(1+\sqrt5)/2$. Choose
$N=F_k$ equal pieces with $F_0=0$ and $F_1=1$. In each
piece apply the free turn with angle $(x+2\pi N)/N$ and
the usual ratio, then a pulse of angle $z/N$. Compared
with the slow split, the triplet is identical and the
doublet accumulates an extra phase of $2\pi\rho N$ over
the opening. The doublet drive commutes with this phase.
The Fibonacci recurrence gives

$$
 F_{k+2}-\rho F_k=(-1/\varphi)^k,\qquad
 |F_{k+2}-\rho F_k|\le 1/F_k.
$$

The first identity holds at zero and one and both sides
obey the same recurrence. The second follows by induction
from $F_k\le\varphi^k$. Hence the extra doublet error per
opening is at most $2\pi/N$ in operator norm.

For signs following several openings the operator errors
add along each hand by unitarity. A reset begins a fresh
hand. No opening feeds two signs, since each step
permutes the hands and the reading resets either outcome.
Both block norms stay $1/\sqrt2$ for the analyser and the
reset, so the probability errors obey the same additive
bound. Couple the two sets of draws with common uniforms.
Condition on the delivered settings and triggers. With $m$
home openings, all $|z|\le Z$, the chance of **any**
unequal sign through the window, and hence total variation,
is bounded by

$$
 \frac{m}{N}\left(\frac{\pi Z}{24}+2\pi\right)
 \le \frac{m(11Z+528)}{84N}.
$$

Here $\|[P,B]\|\le1/2$. The [calculation](study.py)
uses every active opening in the window, rounds the
largest absolute measured contrast divided by three up
to an integer and uses $3<\sqrt{12}$. It selects the
first Fibonacci count with this last bound below 0.001.
Any larger Fibonacci count works too. This is a bound
for the ideal matrices, conditional on these settings.
It makes no numerical simulation claim about such large
angles. The other repair and field records do not depend
on the hand. This family changes the allowed operations,
so exclusions for the single exponential and either
single separated order can hold.

### Through the last private read

The same argument covers whole journals. The
[delivery rule](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/versions.js)
advances a home until it seals. Each delivery turn uses
the free hand alone, so put $z=0$ and use the same extra
$2\pi N$ as during active repair. On a connected graph of
$n$ homes every home knows the full set of origins within
$n-1$ forwarding steps and seals by the next step. The
[Spindle hand](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/spindle.js)
is read at that seal, even if its last reset preceded
delivery. The delivery length and the decision to seal
are independent of the signs.

The [complete count](seals.py) checks all seal indices and
the private firing mask in the three bound files for each
joint settlement. It sums turns through each local seal.
Use the same conservative $Z$ even for pure delivery.
Conditional on the recorded settings the ideal operations
admit a coupling of **all** the binary outcomes with
failure probability at most the displayed bound. When
every sign agrees, every subsequent record commitment and
delivered packet also agrees. Any test using those records
therefore changes its acceptance probability by at most
that amount. This includes a comparison of all private
seals, stronger than the shared interface of the two named
receivers. The count is an audit of the full construction.
It attributes no access to another home's seal to a receiver.

The bound concerns the exact ideal probability laws at
these settings. The check of finite precision on the first
48 reports does not extend to an execution of the split
alternative. Neither a common draw in this argument nor
an individual pseudorandom seed is an observer input.
