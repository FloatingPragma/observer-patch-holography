# How much of a clock reference can carry a known phase?

This is a finite test of the [reference and hand experiment](README.md)
on level-indexed repair v0.1. The clock interpretation is a hypothesis.
The final law remains open.

Call a preparation **marked** if an observer knows in advance which
of three positions a fixed hand measurement will report with certainty.
A report can be the next payee. Mixing marked preparations means
choosing among them with ordinary probabilities. The mark may remain
in an earlier notebook.

**Result.** In finite dimension, the reference driving a sharp
three-position modular clock at the paper's increment can contain
at most **3/13** by weight of marked preparations. This is sharp
and independent of the hidden dimension. A separate bound below
allows imperfect detectors without assuming sharp sectors.

## The exact obstruction when every preparation is marked

Let the reference be $\sigma=\sum_j B_j$, where $B_j$ is the sum
of the weighted preparations marked j. Take one measurement with
positive effects $E_j$ summing to the identity. Certainty means
$\operatorname{tr}(E_jB_j)=\operatorname{tr}(B_j)$. Positivity
gives $(I-E_j)B_j=0$ by taking the squared Hilbert–Schmidt norm of
$(I-E_j)^{1/2}B_j^{1/2}$. Likewise $E_k B_j=0$ for $k\ne j$.
Hence every $E_j$ commutes with $\sigma$ on its support. The
modular unitary $U_t=\sigma^{it}$ leaves every probability for that
measurement unchanged at every t. Restrict to the support of
$\sigma$ throughout.

This conclusion also applies when the observer can resolve many
more initial records and groups them by the predicted phase. A
classical mixture of such preparations cannot advance this hand
by its own modular action. It can still drive an apparatus by
paying for a physical change.

## Sharp fraction with hidden levels

Let $P_0,P_1,P_2$ be the three orthogonal phase projections summing
to identity. Require a positive step t and a modular rotation on
the whole clock space,

$$U P_j U^\dagger=P_{j+1\bmod 3},\qquad U=\sigma^{it}.$$

Reversing the orientation relabels the sectors. This is a stronger
premise than seeing three ticks on selected inputs. Suppose
$0\le B\le \sigma$ is a mixture of marked preparations with the
probabilities included, so its trace f is their fraction of the
reference. Then $B=\sum P_j B P_j$.

1. With $\omega=e^{2\pi i/3}$ let $D=\sum \omega^jP_j$. Then
   $DU=\omega UD$ and D commutes with B. It maps the eigenspaces
   of U around triples of eigenvalues $z,\omega z,\omega^2z$.
   The three spaces have equal dimension. Their compressions of
   B have the same eigenvalues because D intertwines them.
2. The reference preserves each such eigenspace. At each rank in
   descending order its eigenvalue on each of the three spaces is
   at least the corresponding eigenvalue b of the compressed B.
   Indeed the span of the leading eigenvectors of that compression
   gives a subspace on which the reference is at least b.
3. For any two of these three reference eigenvalues $\lambda,\mu$,
   $t\log(\lambda/\mu)$ differs from a nonzero third turn by whole
   turns. Their ratio, larger over smaller, is at least
   $r=\exp(2\pi/(3t))$. Thus in increasing order the three values
   are at least $b,rb,r^2b$.

The traces add over the compressions even if B mixes different
eigenspaces of U. Summing all ranks gives

$$f \le \frac{3}{1+r+r^2}.$$

At $t=2\pi/(3\log3)$ the ratio r is three. The paper's example
attains the bound. In its energy basis use
$\sigma=\operatorname{diag}(1,3,9)/13$, the three Fourier
positions and $B=I/13$. The remainder has weights $(0,2,8)/13$.
The Fourier hand rotates one place, and the equally weighted
mixture of the three marked positions can supply exactly $3/13$
of that reference. A rescaling to half the step, with r equal to
nine, reduces the ceiling to $3/91$.

## Allow a noisy predictor and a general measurement

Take an arbitrary mixture of three labelled groups
$\sigma=\sum B_j$ and any three effects as in the first argument.
Define $e_s=1-\sum_j\operatorname{tr}(E_j U_s B_j U_s^\dagger)$,
the probability of **losing the original label** at time s.
For all real t,

$$e_t+e_{-t}\le 2(1+4t^2)e_0.$$

Here is a direct proof. Realize the measurement by the isometry
$Vx=(\sqrt{E_0}x,\sqrt{E_1}x,\sqrt{E_2}x)$ with output block
projections $P_j$. Put $K=[\sqrt{B_0},\sqrt{B_1},\sqrt{B_2}]$
with input block projections $Q_j$. Then $KK^\dagger=\sigma$.
Write $A_s=V U_s K$. Expanding the squares shows

$$\sum_j\|P_j A_s-A_s Q_j\|_2^2=2e_s,$$

where the norm is Hilbert–Schmidt. Form the self-adjoint block
matrix H with zero diagonal and upper right block $A_0$, and put
$R_j=P_j\oplus Q_j$. Apply $g(x)=x|x|^{2it}$, with $g(0)=0$.
Its upper right block in $g(H)$ is $A_t$ and its lower left block
is $A_{-t}^\dagger$, by the singular values of $A_0$.

On each real half-line the derivative of g has magnitude
$\sqrt{1+4t^2}$. For opposite signs use $|g(x)|=|x|$ and the
triangle inequality. In an eigenbasis of H each commutator entry
is multiplied by a divided difference of g, or both entries are
zero. Consequently

$$2(e_t+e_{-t})=\sum_j\|[R_j,g(H)]\|_2^2
\le (1+4t^2)\sum_j\|[R_j,H]\|_2^2=4(1+4t^2)e_0.$$

If the error at the starting mark and the error in predicting
the advanced position are each at most $\epsilon$, then
$e_0\le\epsilon$ and $e_t\ge1-\epsilon$. This requires
$\epsilon\ge1/(3+8t^2)$. If the reverse position is also predicted
to that accuracy, the requirement is $\epsilon\ge1/(2+4t^2)$.
A second forward step can stand for a reverse step only with a
three-step period on the relevant measurement. At the printed
increment the two lower bounds exceed 3% and 6% respectively.

These are incompatibility bounds for a specified common reference,
step and detector. The triggered releases are interventions. Their
agreement does not itself establish free modular evolution.
[Arithmetic checks and an explicit control](bound.py) verify the
finite examples and numerical thresholds. The general proof is above.
