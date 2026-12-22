# Does reversing the sign preserve forward motion?

**A fresh third move has a different probability for a double and a
vacancy, even after pooling every direction.** On the blank L0 preparation
the difference is $-1.192\,10^{-11}$ per opening. An approved hold changes
by exactly the same amount. The next ready answer at the second receiver
predicts both changes. This is an admission effect.

[Native calculation](forward.py) · [A single return](../RETURN_TIME.md)
· [The inverse-turn control](../SELF_START.md)
· [Clock reading after a sharp launch](SHARP.md)

## 2a · Three records to compare

Start with a double or vacancy at home 0 on [Duet L0](../../SPEC.md).
All other loads are single, all edges blank and all reserves 19. Supply
the ground ray $e_0$ on the sign and $e_4$ on the singles. At this
reserve the smallest possible ready probability fixes the ground ray.
The largest puts a hand in the upper doublet. Its polarization is free.
Run the ordinary lottery. No tag or work outcome is selected.

1. Pool all six paths $0\to j\to k$ with $k\ne0$. Require the first
   question on the lists of 0 and $j$ to be their common approved
   move. The next question of $j$ must be the first question of $k$,
   also an approved move. Count misses as zero. Call the probability
   of a match $H$.
2. Among these matches read $k$'s next answer on any question before
   the action, keeping partner waits. Call its ready probability $r$.
3. For the movement score, require the next question at $k$ to be a
   shared approved move to a fresh peer $h\ne j$. It must be $h$'s
   first question since release. Pool all twelve paths. For the hold
   score change only the final setting. Report both per opening.

| Sign | Two moves $H$ | Next ready $r$ | Third move per opening | Hold per opening |
| --- | ---: | ---: | ---: | ---: |
| Double | .000150331480144 | .326716696919 | .000001092151737 | .000001092151737 |
| Vacancy | .000150331480144 | .326720262216 | .000001092163655 | .000001092163655 |

The clock records are the named local questions, joined by their
common contacts. Fresh means a home outside this path with no earlier
question. A third move need not increase the shortest distance from 0.

**Why the probabilities sum.** Each selected movement uses 13 slots
of the 1,200-entry lottery. For the two-move match there are 335 slots
touching a pending home before the first movement and 250 before the
second. For the three-contact match the counts are 420, 335 and 250.
The [checker](forward.py) verifies these counts from all twenty origins.
Other proposals touch no pending home and cannot affect a future
required edge, hand or price. The lone sign persists. Each new holder's
next question arrives with probability one. The local lists identify
at most one path per match. The hands on an odd transfer factor after
the swap. The sharp measurement reads the departed single, which is
never needed again. The checker also sums the native branches and
verifies the carried ray on both legs of the blank comparison.

## 1 · Predict the difference before measuring the third step

The calibration takes sharp first replies at three reserves on
separate copies. The upper columns at the lower reserves are unused.

| Reserve | Ground | Score one | Upper |
| --- | ---: | ---: | ---: |
| 19 | $p_0=.304982769$ | | $d=.359201102$ |
| 18.5 | $p=.314663961$ | $q=.334958043$ | |
| 18 | $p'=.324652467$ | $q'=.345590753$ | |

One approved transfer 0→6 gives the next ready rate $m=.315969029$.
Thus $\chi=(m-p)/(q-p)=.064307806$ is the excited weight after this
oblique turn. The ready rule gives the signed relative advance
$-\delta$ to score one, with $\delta=\log(q/p)=.0625$.
The relation of phase to log rate is an input of the instrument.
The [independent beat](SHARP.md) tests that relation on another route.

### What survives the sum over ports

Use the [port frame](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) on the triplet.
Write $g=N_1$ for the real ground direction in that frame and
$P_u=(I-N_u N_u^\top-i[N_u]_\times)/2$ for the turning projector.
A moving hand with sign $t$ receives $I+B_tP_u$ where
$B_t=e^{-it\theta}-1$. Here $t=+1$ for a double. The port and angle
conventions come from the law. The price part of a ready amplitude
is scalar on a fixed price, and the link phase is common on this
triplet. The first and second movements each cost one unit.

Let $a_u=g^\dagger P_u g$ and $v_u=P_u g-a_u g$. Port 1 has
$a_1=0$ and $v_1=0$. Ports 0 and 5 both have $a=2/5$. The calibration
$2a(1-a)(1-\cos\theta)=\chi$ gives $\theta=\pi/6$ on the small
positive branch. The three distinct port directions have pairwise
dot product $c=1/\sqrt5$. Expanding the projectors gives

$$
R=\Re(v_5^\dagger v_0)
  =\frac{1-3c^2+c^3+c}{4}-a^2
  =\frac{3(\sqrt5-1)}{50}>0 .
$$

The six paths use each ordered pair of distinct ports exactly once.
For order $u,v$ put $C_u=1+a_uB_t$. Starting just after the first
turn, the next ready filter and the second turn give unnormalized
ground amplitude

$$
A_{uv}(t)=\sqrt p\, C_v C_u+
             \sqrt q\,e^{-i\delta}B_t^2\, v_v^\dagger v_u .
$$

Its full squared norm before ground projection is $p$ for first
port 1 and $m$ otherwise. Those norms include the actual second
approval weight. Their sum is $W=2p+4m$. The four paths containing
port 1 give no sign difference. For the remaining two, the inner
products add to $2R$. With $B=B_{+1}$ and $C=1+aB$ the squared
ground amplitudes therefore differ in sum by

$$
\begin{aligned}
G &= \sum_{u\ne v}\left(|A_{uv}(+1)|^2-|A_{uv}(-1)|^2\right)\\
  &= 8\sqrt{pq}\,R\sin\delta\,\Im[(\bar C B)^2],\\
\Im[(\bar C B)^2] &=2(1-2a)\sin\theta(1-\cos\theta)>0 .
\end{aligned}
$$

In particular the imaginary part of the port overlap drops out.
The real part survives. All the factors determining the sign of $G$
are now fixed. The predicted double-minus-vacancy contrasts are

$$
H=\frac{13}{335}\frac{13}{250}\,p_0 d^2 W,\qquad
\Delta r=(p'-q')G/W=-.000003565296717 .
$$

For each prefix the third contact has two fresh choices of peer.
Extending the required lists multiplies its probability by
$2(13/420)d$ times the holder's next ready probability. Both
settings are funded and equally likely. Thus

$$
\Delta P_{\rm move}=\Delta P_{\rm hold}
   =2(13/420)d\,H\,\Delta r=-1.191810837\,10^{-11}.
$$

The nonzero sign follows from the factorization. The replay checks
the numerical values on the complete finite set of paths.

## Controls and scope

* **Frame.** Permuting the port names or exchanging the two oblique
  directions only reorders the pooled words. The sharp input rates
  fix the required score subspaces at these prices. An untouched
  peer in any upper polarization gives the same approval and its
  outgoing tags are summed. No such relabelling preserves every
  clock and motion record under sign reversal on this preparation.
* **Clock.** Conjugating the ready amplitudes exchanges the two
  pooled readings. Retaining their magnitudes alone gives
  $.326718998$ at both signs. These change the instrument. With
  the original rule an upper launch instead gives $.382367582$
  for either sign.
* **Written contacts.** Prepare the [two circuits](BILL.md) with
  two laps each, cancelled writers, and the probe at 11 with 23 half
  units. Supply the ground ray there. Reverse both writers, their
  partners and the probe together. Repeat the same twelve-path
  score from 11. For writer signs $(t,t)$ the two move probabilities
  in double, vacancy order are $7.062115282$ and $7.062003427$
  in units of $10^{-6}$. With $(t,-t)$ they are $7.018169579$
  and $7.018443583$ in those units. Future peers have different
  readiness rates here. The replay weights each separately. The hold
  score still agrees with the move score on every path.

**2b · Inertial comparison.** These are calculated probabilities
of selected local records in the free lottery. No finite sample
precision is claimed. An orientation-blind timing difference
alone would confound an inertia estimate. The final move fraction
among the two approved settings stays exactly one half. This
comparison supplies no independent momentum, rest mass splitting
or identification of sign reversal with a physical symmetry.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.forward
~~~
