# Can the observers read the signed coupling?

[The clock comparisons](CLOCKS.md) leave two assignments tied.
Here observer 0 and A compare an occupation loss, an occupation
gain and the change in signed electric inflow. These predictions
use the same filled word, before emptying any modes. They
distinguish the declared cyclic coupling on that preparation.
They give no Standard Model identification.

## 1 · A pair of local records

Retain the occupied spin-up mode of one component at 0 and
the opposite parity mode of the same component at A. Start
the latter empty. On a check, resolve the occupations of
all *other* orbitals and the electric words on all *other*
links. Keep the two retained modes and the intervening link
coherent. The uniform counter is invariant. The surviving
projector $P$ has rank two on the accessible number and Gauss
sector. The source occupation can stay or move. Its location
fixes the one unmeasured flux by Gauss.

The final reading also resolves both retained modes and that
flux. Compare signed incoming minus outgoing change at both
homes. On a transfer it must be $-p$ at 0 and $p$ at A modulo
13. The [count reader](transfer.py) retains failed checks and
stays, declines to name a coupling without a transfer, and
rejects inconsistent copies. The electric assignment predicts
$(-1,-1,-1,3,0)$ and the global assignment predicts five zeros.
Either prediction can fail on the joint records. Both branches
keep the same links, word alphabet and preparation schedule.

In the direct comparison all homes read once at the end.
The second instrument checks the spectators repeatedly, each
time on a fresh interval of the same duration within a trial.
Every failed check counts against the transfer probability.
Both designs require matched exposure boundaries at the
participating homes and comparisons of their records. These
are supplied apparatus operations. A scheduled comparison
alone does not establish common proper time.

## 2 · Two independent predictions of a positive signal

Use $x=0$, $y=\mathrm A$ and write $W$ for the squared spin-hop
matrix element. Let $D$ be the squared Wilson diagonal at the
target, $V$ the sum of its squared off-site elements, $M$ the
selected mixing, $S=48|q|$ and $f_p$ the link price for the
trial coupling. In the two words, subtract the initial diagonal
energy and absorb the hop phase into the second word. The
[compressed generator](transfer.py) has off-diagonal $a$ and
second diagonal $\Delta$ with

$$
 \begin{aligned}
 a&=\sqrt W[1+\lambda(2S-(2M+f_p)/3)],\\
 \Delta&=2M[1+\lambda(2S-2M/3)]
    +f_p[1+\lambda(2S-4M/3)]\\
    &\quad+\lambda[D+2(V-W)/3].
 \end{aligned}
$$

For the diagonal, the two local traces each increase by $M$.
The sum of squared on-site mixings in the occupied contraction
is unchanged. The doubly occupied target adds two diagonal
Wilson elements in that contraction. It also adds the incoming
hops from occupied neighbours except for the removed source.
These give $D$ and $2(V-W)/3$ after the half shares. Each end
has half the link price.

For the single substitution in the off-diagonal, contract one
spectator in the normal ordered product. With $P_o$ the occupied
one-body projector in the initial word, the matter correction
is the matrix element of

$$
 -\lambda\sum_{ij}G_{ij}
 [k_i\,\operatorname{tr}(P_o k_j)-k_i P_o k_j].
$$

The direct term gives $2\lambda S$ times the hop. The exchange
term uses the source entry $-M$ with contact factor
$(1+1/3)/2$. The electric anticommutator takes the average of
the two electric words, giving $-\lambda f_p/3$ times the hop.
A face character changes other links and drops out. A separate
[determinant calculation](test_transfer.py) replaces a single
occupied column on Level 1, polarizes it with both relative
phases and checks the gap and amplitude. It handles the
unmeasured contact phase in the connection representation,
where the transferred column carries the matching link phase.

For $T$ in transport units the compressed amplitude in modulus
is $a|\sin(\Omega T)|/\Omega$ where
$\Omega^2=a^2+\Delta^2/4$. The forecast from the clocks
does **not** use the charge, $a$ or $\Delta$. For either tested
magnitude, $M\le18$, $S\le144$, $f_p<9$ and $D+V<28$. Hence
$a\ge\sqrt W$ and $\Omega<50$ for the stated couplings.
Write $\tau=fT$ for two receiver ticks in step units with
$f=1/2$. Require $100\tau<\pi/2$ over the whole inferred
interval. The amplitude is then at least
$2\sqrt{W/f^2}\,\tau/\pi$. Both input intervals come from
the clock records. The remaining error accounts for leaving
the two-word subspace.

## 3 · Keep the failures in the probability

For $Q=I-P$, a single step of duration $s$ satisfies

$$
 \|P e^{-isH}P-e^{-isPHP}P\|\le s^2\|QHP\|^2/2.
$$

Integrate the equation for $Q e^{-isH}P$ first to bound it by
$s\|QHP\|$. Substitution in the equation for the retained block
and integration give the claim. Telescoping $k$ contractions
gives error at most $T^2\|QHP\|^2/(2k)$. The product is an
unnormalized amplitude for **every** check to pass. Subtract
the error before taking the positive part and squaring.

Here is a size-dependent bound for the actual filled preparations.
In either column, subtract its own mean. The residual norm is at
most $100\sqrt n$ for $n$ homes. Thus $\|QHP\|^2\le20000n$.

* On a connection, one-body transitions out of an occupied
  determinant use $A_i=(I-P_o)k_iP_o$, now taking $P_o$ for the
  column in question. In the $X$ basis mixing is diagonal.
  Transport has squared row norm below 28 for each of twenty
  orbitals per home. Splitting between the two ends gives
  $\max_i\|A_i\|_F^2\le560$ and
  $\sum_i\|A_i\|_F^2\le560n$. The one-body block norm is below
  23 by the seven possible spin entries per transport row,
  Cauchy-Schwarz, and $B_j^2=T_j^2+M_j^2$.
* For single substitutions the direct terms are bounded in
  Frobenius norm by $[1+2\lambda(144+14)]\sqrt{560n}$.
  Each entry is split with nonnegative shares. The occupied
  trace is at most 144 in modulus. The field bound 14 covers
  half shares of three electric prices together with three
  face shares. Use both the incoming and shifted electric
  prices in the anticommutator. Magnetic factors can be bounded
  pointwise in the connection representation and then integrated
  with the normalized electric word. The exchange term
  $\lambda\sum_i A_i P_o\sum_jG_{ij}k_j P_o$ costs at most
  $4\lambda\cdot23\sqrt{560n}$, since each output row meets at
  most four stars and the inner sum has norm at most twice 23.
* For double substitutions project
  $\sum_{ij}G_{ij}A_i\otimes A_j$ onto the antisymmetric two-body
  spaces. The normalized wedge matrix elements already include
  both orders of the pair. Projection cannot increase Frobenius
  norm. Each entry has at most four contributions from the two
  endpoint choices in each factor. Cauchy-Schwarz and
  $\sum_j G_{ij}^2\le4$ give at most $4\lambda\cdot560\sqrt n$.
* With no orbital substitution the remaining fluctuation is a
  sum of distinct face characters with coefficient at most
  $1+2\lambda\cdot144$. Their electric shifts are orthogonal,
  and there are fewer faces than homes. This contributes at most
  $(1+288\lambda)\sqrt n$. The counter contact annihilates both
  columns. The sum of the four estimates is below $100\sqrt n$.

The report applies this bound twice. A single final comparison
uses the short ticks of the unfiltered test. Its lower probability
is positive but tiny. For the controlled clock settings use
$2^{25}$ intervals per trial. On all four levels the calculated
lower probability then allows fewer than 100000 independent
trials per component for joint miss risk 0.01 across the five
components. This uses $(1-p)^N\le e^{-Np}$ and a union bound,
conditional on the calibration intervals and ideal checks.
Calibration has its own risk budget. The frequent checks require
many operations. Neither protocol has been run in the Collider.
