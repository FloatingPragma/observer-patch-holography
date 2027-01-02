# One long gap anywhere in the record

**Physics Commons PC-005056 · extension in every dimension.** Suppose
a binary record w contains $0^{d-1}1$ and cannot be produced with
certainty by a d-state machine. Then

$$
P_d(w)\le 1/e.
$$

The [first-tick proof](README.md) covers a long wait at the start.
Here the observer can also see the long gap between two ticks anywhere
in the word. In particular an adjacent shorter gap can come on either
side. The proof still allows arbitrary correlation of each output
with the next state. The same result holds with 0 and 1 interchanged.

Use the [machine and notation](README.md#which-continuations-break-every-cycle)
of the first proof. Write $c=1/e$, $a_s=P_s(1)$, and take $d\ge2$.
Use positive kernels and then take a limit as before. The one-state
case follows by the Bernoulli bound.

## A weighted inequality for two tick times

On one [last-exit skeleton](README.md#a-conditional-single-tick-bound)
with k states, prescribe a late time $N>k$ and any earlier time J.
Write $p_N,p_J$ for the two conditional probabilities. For
$0\le\lambda\le1$,

$$
p_N+\lambda p_J\le\exp(\lambda-1). \tag{1}
$$

The same argument applies to a first exit of a specified kind.
Fix the exit rule throughout the trial. At each step some transitions
are exits, and every earlier edge must be a non-exit. Conditional on
a skeleton including its final exit edge, the excursions use only
non-exits. Their factorization is unchanged. The weight $\lambda$
is fixed before conditioning on jump laws and lengths. Use a common
weight whenever averaging (1) over skeletons.

To see this, use the simplex mixture in the first proof. Condition
also on the infinite list of positive jump lengths. Each time can
now be attained by at most one count. A positive count has mass
at most $c_k<c$. If the earlier time has mass at most c then the
sum is at most $c(1+\lambda)\le\exp(\lambda-1)$. Otherwise the
earlier time must use count zero, of mass $v=(1-p)^k>c$, where
p is the parameter of the count law in that proof. The ratio of
the mass at count m to that at $m-1$ is
$p(k+m-1)/m\le kp\le-\log v<1$. The later time therefore has
mass at most $-v\log v$. Maximizing $v(\lambda-\log v)$ gives
(1). Integration preserves the inequality.

## A shorter gap after the long one

Take $0\le r<d-1$ and ask for

$$
1\ 0^{d-1}1\ 0^r1.
$$

Fix the initial state s. Given a tick from state t, put
$g_t=P_t(1\,0^r1)/a_t$. Write $a=a_s$ and $h=g_s$.
Conditional on the first 1 from s, wait for the next tick. Let
$\tau$ be its time, starting with 1 at the first new use, and t its
state just before emission. Score

$$
g_t\mathbf 1_{\tau=d}+\lambda\mathbf 1_{\tau=r+1},
\qquad \lambda=\max(0,1+\log h).
$$

Here $0\le\lambda\le h$. The extra term has expectation
$\lambda h$. Thus the word probability equals a times the expected
score less $a\lambda h$.

Put $C=\exp(\lambda-1)=\max(c,h)$ and
$A=c h+(1-c)\lambda\le C$. On a skeleton of fewer than d states,
the conditional expected score is at most C by (1). When its
terminal state is s it is at most A, since the late mass is at most
c and the two times are disjoint. On a skeleton of d states only
the late time is possible among these two, and attaining it requires
no excursions.

Consequently an upper bound on the expectation comes from the
following payments. On a tick at time d with d distinct states up
to it, pay $g_t$. On every other tick pay A when $t=s$ and C
otherwise. The comparison is in conditional expectation on each
skeleton. The new payments can be bounded by conditioning instead
on the [potential zero path](README.md#what-the-short-skeletons-leave-to-prove).

If the first d states of that path repeat, the payment is at most C.
If they are distinct and end at s, this is still true since
$g_s=h\le C$. Otherwise s occurs earlier. Stops before reaching s
pay at most C. Given survival to s, stop there with probability a
and receive A, or continue and receive at most one. This gives
the word probability bound

$$
a\left(\max\{C,1-a+a A\}-\lambda h\right). \tag{2}
$$

For the first term of the maximum use $C-\lambda h\le c$,
since $-h\log h\le c$. The second gives

$$
a(1-a)+a^2 c h+a\lambda\,[a(1-c)-h].
$$

* If the bracket is nonnegative, use $\lambda\le h$. The result
  is at most $a(1-a)+a^2h-ah^2\le a(1-a/2)^2\le8/27<c$.
* For a negative bracket with $h\le3/4$, omit the last term.
  The maximum of $a-(1-3c/4)a^2$ is $1/(4-3c)<c$ since $1/3<c<1$.
* For a negative bracket with $h\ge3/4$ use
  $\lambda\ge1+\log(3/4)\ge2/3$ and $h\le1$ in the positive
  term. This gives at most $a/2-(1-c)a^2/3$. It increases on
  $[0,1]$ since $c>1/3$, and its value at one is below c.

Thus (2) is at most c.

## A shorter gap before the long one

First prove a restriction on any two distinct states s and t.
Let

$$
H=\max_z P_z(0^{d-1}1).
$$

Then

$$
a_s a_t H\le c,\qquad
H>1/2\ \Longrightarrow\ \min(a_s,a_t)\le1-H. \tag{3}
$$

Stop at the first tick or on first reaching $\{s,t\}$ before a
tick. If starting outside the pair, condition on the last-exit
skeleton up to this stop, including which exit was taken. For the
paths ticking first there are at most $d-2$ states on the skeleton,
so a tick at step d costs at most c conditionally.

For entrance to the pair at v by zero edges, let J denote the
number of zeros through entrance. The skeleton has at most $d-2$
states before the exit. Thus $J=d-1$ has positive excess. Given
this skeleton write $p_j=\Pr(J=j)$. The desired conditional
probability is

$$
a_v p_{d-1}+\sum_{j<d-1}p_j P_v(0^{d-1-j}1)
\le a_v p_{d-1}+(1-a_v)\max_{j<d-1}p_j .
$$

The possible positive delays from v are disjoint and start with
zero. Put $b=a_v$. If $b\le1/2$ the last expression is at most
$1-b$. If $b\ge1/2$ apply (1) with $\lambda=(1-b)/b$ to get
at most $b\exp(1/b-2)$. Starting in the pair gives the elementary
bound $1-b$, also within the latter bound for $b\ge1/2$ since
$\exp(\lambda-1)\ge\lambda$.

On $1/2\le b\le1$, the function $b\exp(1/b-2)$ decreases from
$1/2$ and $b^2\exp(1/b-2)$ increases to c. In the other range
$b(1-b)\le1/4$. Since $a_s a_t\le b$ at either entrance, averaging
proves both claims in (3).

Now ask for $1\,0^r1\,0^{d-1}1$ with $r<d-1$. Fix the first
state s, write $a=a_s$, and let $h_t=P_t(1\,0^{d-1}1)/a_t\le H$.
Set $h=h_s$. Conditional on the first 1, let $p_t$ be the probability
of r zeros and reaching t, before asking for the next 1. Thus
$\sum p_t\le1$. An early and a late next tick are incompatible,
so $\sum p_t a_t\le1-h$. The word probability is

$$
y=a\sum_t p_t a_t h_t\le H(1-h).
$$

Suppose $y>c$. By (3) all terms $a a_t h_t$ with $t\ne s$ are at
most c. Hence $h>c$ is necessary. It follows that
$H>c/(1-h)>1/2$. Also $aH\ge y>c>H(1-H)$. Thus $a>1-H$
and the second part of (3) gives $a_t\le1-H$ for every $t\ne s$.

Put $u=p_s a\le1-h$. Since $\sum_{t\ne s}p_t\le1-u$ and
$H(1-H)\le1/4<h$, we obtain

$$
\begin{aligned}
y&\le u h+(1-u)H(1-H)\\
 &\le h(1-h)+hH(1-H)\\
 &<1/4+(H-c)(1-H)\\
 &\le1/4+(1-c)^2/4<c .
\end{aligned}
$$

Here $hH<H-c$ follows from $y>c$ and the upper bound $H(1-h)$.
The last comparison follows from $4/11<c<1$.
This is a contradiction.

## Why this covers every occurrence

If any 1 follows at least d zeros, use the single-tick bound.
If the word starts with $0^{d-1}1$, use the [first proof](README.md).
Otherwise the specified occurrence gives a complete gap of $d-1$
zeros between consecutive ticks. If some complete gap is shorter,
two adjacent gaps give one of the cases just proved. If every
complete gap has $d-1$ zeros, a final silence of d or more zeros
gives the [long silence test](README.md#a-long-silence-after-the-tick).
The remaining words have fewer than d leading and trailing zeros
and only complete gaps of length $d-1$. They are factors of the
periodic word with period $0^{d-1}1$ and admit certainty.

The same proof of the [block substitution](README.md#changing-the-alphabet-of-blocks)
applies. This result leaves open the general case without such a
factor or coding.

## Two disjoint waits of opposite kinds

A second consequence of the entrance argument applies even when
neither wait is as long as $d-1$. If the record contains
**disjoint** factors $0^m1$ and $1^n0$, in either order, with
$m,n\ge1$ and $m+n>d$, its probability is at most $1/e$.
One can take $m,n\le d$ by shortening the beginnings of the runs.

Sort the one-use probabilities of a 1 as
$p_1\le\cdots\le p_d$, counting ties. Set

$$
f(b)=
\begin{cases}
1-b,&0\le b\le1/2,\\
b\exp(1/b-2),&1/2\le b\le1.
\end{cases}
$$

This function is decreasing and at least c. Stop at the first tick
or on reaching one of the $d-m+1$ states with largest probabilities,
whichever comes first. There are only $m-1$ states outside this
set. For a tick first, the requested time $m+1$ has positive excess
over every such skeleton. For entrance by zeros, the required
immediate-tick arrival after exactly m zeros also has positive
excess. Thus the proof of (3), with m in place of $d-1$, gives
a conditional bound $f(a_v)\le f(p_m)$ at each entrance state v.
The same bound holds if the path starts there. Hence

$$
\max_z P_z(0^m1)\le f(p_m),\qquad
\max_z P_z(1^n0)\le f(1-p_{d-n+1})\le f(1-p_m).
$$

The second inequality interchanges the bits and uses $d-n+1\le m$.
The two factors have no shared emission. Given the earlier one, the
later one starts from some distribution on the same states, even if
there are intervening uses. Their bounds therefore multiply. With
$b=\max(p_m,1-p_m)$ the product is $b^2\exp(1/b-2)\le c$ as
in (3).

For example, at six states take `000011110`. Use the first five
outputs `00001` and the last four `1110`, giving $m=4,n=3$.
They test the same sorted probability $p_4$ in opposite directions.
The word has deterministic complexity eight since its final `10`
is unique and its final `0` occurs earlier. Neither bit repeats five
times in a row. The estimate here is for six states.
