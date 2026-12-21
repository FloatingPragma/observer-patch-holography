# How much work was stored before the charge crossed?

**Observers 0 and 1 can measure the work on their contact from returns
and waits alone.** Six event probabilities give the squared signal
when its magnitude is common. Fifteen test that premise even when
launch prices, orientations and their proportions are unknown. On
32 preparations the readings recover zero, one or four units. A
[separate phase measurement](ECHO_PHASE.md) tests the signed reading.

[Native preparations](release.py) · [Reader](power.py) ·
[Probabilities](power.json) · [Inversion](Power.lean) ·
[Mixtures](Spread.lean) · [Second movements](RACE.md)

## 1 · Prepare a source and a single travelling sign

Use [Duet L0](../../SPEC.md). A double has sign $t=1$ and a vacancy
$t=-1$. The other homes are single after preparation. A load exchange
moves the sign from 0 to 1 and starts the two observers' records for
this test. Track the same sign back to 0 by the shared change of
loads. A hold can also have an odd sum of loads. It scores no return.

Weigh the contact **before** this passage by a different instrument.
Use the paired reserve bills with any load release deducted. Withhold
these bills, the signed edge, the circuit history and the launch prices
from the timing reader. Two preparations supply the comparison.

* **Two writers.** Follow the [funded paths](VOLUME.md) with the
  writer at 0–1 or 12–13 and the two released halves delivered to
  0–1. Reverse the writer by exchanging the initial vacancy and double.
  The strict contact removes two units of load cost and credits one
  unit of reserve, leaving one on its edge. A quiet question on the
  other edge leaves zero there. Give the probe at 6 sign $t$ from
  opening. Use level 4 throughout at opening. Start with seven halves
  per home except $r-1,r-1,r+1$ at 0,1,6 and $16+3(9-r)$ at 16.
  The latter home takes no part in the preparation. The whole budget
  is 160 halves for every writer, sign and price. After 6 to 0 the
  two crossing labels are both $r$. Use $r=9,10$ and also the shifted
  controls below.
* **Circuits.** Place just the probe at 0 with every price 40 or 48
  halves. Move once or twice around 0–1–2–3–4–0 in either direction.
  The paired debits for 0–1 are 1 on the first tour and 3 on the
  second. All other edge bills are excluded. The two crossing prices
  can differ. Both probe signs are used.

Keep successful moving settings, work answer 3 and phase tag 4 at
each new single through entry. These words have positive probability.
Their exact ordered probabilities including offers range from about
$3.65\,10^{-74}$ to $7.16\,10^{-19}$. This is a calculation on the
native branches, with supplied preparation. Subsequent offers are
free. Every comparison below includes the trials that miss.

## 2a · Count three kinds of events

Each home has its own question list and readiness marks.
For integers $k,l\ge0$ count a hit if the following conditions hold.

1. The next $k$ questions in **both** lists match, each a 0–1 load
   question with 1 waiting. Keep both settings and both replies at 0.
2. The next question in both lists is the same load question returning
   the sign to 0. Sum all work and phase replies.
3. The next $l$ questions at 0 all give a wait there. Include every
   kind of question and every partner.

Separate questions touching neither home have no prescribed order.
A missed prefix scores zero. Let $P_{kl}$ be this hit probability
among all prepared entries. Read $M_{kl}=P_{kl}/(26/250)^k$.
The [lottery](../face_signal/rates.py) gives 250 slots touching
either home, 26 for their shared load and 13 for the moving setting.

Let $a$ be the chance of ready at 1 after entry, $b$ the corresponding
rate at 0, and $u$ the rate at 0 after the return. On the upper hands,
each wait preserves the ray and every surviving prefix preserves the
prices. No offer avoiding both homes can change their common edge.
Even a possible intervening face release must touch them to change
that edge. The direct reversal restores the original prices. These
facts give the exact comparison for any finite mixture of preparations,

$$
 M_{kl}=\sum_i W_i(1-a_i)^k(1-u_i)^l,\qquad
 W_i=\pi_i (13/250)a_i b_i .
$$

Here $\pi_i$ describes the mixture **after preparation**. An
unfunded or absent return carries no information in this test.
All tested reversals are funded.

### What one more tick resolves

At fixed $r$, a signed crossing of a written value $e$ costs
$C=1-2te$ and leaves both labels $r-C$. A blank crossing starting
at $r+2te$ leaves exactly those labels. Moving the compensating
reserve at 16 keeps the total fixed. Arrival delays through the
first ready answer agree at **every** duration. Even the next two
[movement tests](RACE.md) agree. The first answer after returning
can now differ.

For example, with $r=9,e=-1$ and equal sign weights the immediate
return probability is .04409252 for either explanation. Its joint
probability with a ready answer next at 0 is .03919963 on the written
contact and .03958108 on the shifted blank. Setting the positive
probe fraction to .42250463 makes even the joint probabilities
agree to the displayed precision.

The [two-rate calculation](Release.lean) explains this ambiguity.
Write $m_j=E[a^j]$. First-ready survival through one, two and three
questions gives the first three moments by binomial inversion.
For two distinct rates their sum is $(m_3-m_1m_2)/(m_2-m_1^2)$
and product $P$ is that sum times $m_1$ minus $m_2$. The code
predicts survival through questions four and five. The two joint
probabilities above are $(13/250)z\sqrt P\,m_2$ and
$(13/250)z m_3$, respectively. Equality for a special mixture is
why a single joint rate cannot settle the source.

## Six probabilities for the work

The [independent clock comparison](../free_age/PRICE_CALIBRATION.md)
gives $z=.9692332345$, the factor in readiness from adding one half,
and $\beta=-2\log z=1/16$. The blank controls recover the same $z$
as $(M_{00}-M_{01})/(M_{00}-M_{10})$.
Write $r_0$ for the incoming carrier's price in halves. It arrives
with $r_0-C$ and returns with $r_0$. Hence

$$
 \frac{u}{za}=\exp(\beta te).
$$

Compute $N=\sum Wau=M_{00}-M_{10}-M_{01}+M_{11}$ and
$Q=\sum W(u-za)^2$ by expanding in the six moments $k+l\le2$.
For a common magnitude the two possible multipliers are reciprocal.
The [finite identity](Power.lean) gives

$$
 S=\frac{Q}{2zN}=\cosh(\beta e)-1,\qquad
 e^2=\left(\frac{\operatorname{arcosh}(1+S)}{\beta}\right)^2 .
$$

| Eight preparations pooled per row | $S$ | Work inferred | Work from earlier bills |
| --- | ---: | ---: | ---: |
| Matched blank | 0 | 0 | 0 |
| Strict writer | .0019537609 | 1 | 1 |
| One circuit | .0019537609 | 1 | 1 |
| Two circuits | .0078226778 | 4 | 4 |

The groups use increasing weights 1 through 8 in generation order,
normalized within each group. The prediction for two circuits is
$4S+2S^2$ from one circuit, without a new calibration. The executable
also checks every individual preparation. Errors in recovered work
are below $10^{-10}$ in this calculation.

## Fifteen probabilities test the mixture

The scalar alone averages different magnitudes. For any proposed $s$
form the nonnegative sum

$$
 L(s)=\sum_i W_i[(u_i-za_i)^2-2zs a_i u_i]^2.
$$

Its expansion uses exactly the moments through degree four.
[Spread.lean](Spread.lean) proves that any two finite mixtures giving
the same fifteen probabilities give the same $L(s)$. Exact zero
forces the same reciprocal pair of multipliers on every contributing
arm. Under the crossing rule this certifies a common absolute value
of the signal. Sign remains unresolved. For nonzero loss, if
$a_i,u_i\ge m>0$, the total **return weight** of arms with
$|\cosh(\beta e_i)-1-s|\ge d>0$ is at most
$L(s)/(4z^2m^4d^2)$.

**A half or a mixture?** The [finer payment control](../REAL_TRANSFER.md)
admits a hypothetical half deposit. For a unit probe, $t=1,e=1/2$
gives zero crossing bill and thus $u=a$. The reader tests that
two-rate prediction at a ten-half price. On the native data a
mixture with .25246961 weight on unit preparations and the rest on
blank preparations also gives apparent work .25. This matches the
scalar only. The mixture gives $L=7.1882\,10^{-8}$ against zero for
the fixed half. The half is a detector comparison outside Duet.

These identities concern exact probabilities. Some joint probabilities
are as small as $1.8\,10^{-12}$ even conditional on entry. Arithmetic
agreement is no confidence interval on samples. The zero test would
need uncertainty bounds on the measured probabilities and calibration.

## 2b · What the result establishes

The local work premise is now available from an active probe without
the price records. The [passive clocks](../energy_clock/THEORY.md)
had no crossing and could miss the entire unit. For OW-01 and OW-20
the calculation uses a calibrated unit probe, quadratic costs and
equal sharing. It leaves the physical charge unit and distance law
open. For OW-26 and OW-27 the [source budget](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean#L11)
still requires the relation of this measured work to active mass,
stress, boundary support and a calibrated clock flux. The measured
even response here already follows from signed crossing work. There
is no inferred gravitational pull on this evidence.
