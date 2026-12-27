# Can a clock response survive unchanged questions?

**Yes, in a controlled sense.** Homes 40 and 48 see the same questions and the same sequence of sign products with and without a remote change. The turns in their replies distinguish two contact actions from zero. On eight other preparations two groups of four observers can each recover the opening up to reversing all its signs. Relative products alone leave 2,048 alternatives even after this identification.

This is a fixed-question variant of [Janus Interval](../README.md) using the [same contact decisions](../tail/README.md). Janus remains the reference candidate and the final law is open. The angular clock measures a specified operation. Its dimensionless calibration uses a conditional qubit reference. Elapsed proper time remains open.

[Plan](PLAN.md) · [Rule](rule.py) · [Reader](reading.py) · [Results](results.json) · [Clock transfer](TRANSFER.md) · [Tests](test_turn.py) · [Active return](ECHO.md) · [Paired instrument](PAIRED.md)

A [separate rule with a retained pointer](SHARED.md) tests whether the two ends measure the same activity. It also lets [two surveys](SURVEY.md) recover the map from the authors' readings. The original turn rule below resets its pointer at each word.

An [extension to the rings](../ring/README.md) adds two local relays and a temporary detector turn. It gives the finite classical wave step on both charts. The [quiet fluctuations](../ring/MEMORY.md) remain open.

## 1 · What changes inside the home?

Keep the previous two signed directions $a,p$ at the second and third gateways. A signed direction is the requested port times the verdict. At the next word count the contacts that reverse their targets. Call this number $m$. Count the actual decisions, including the correction after two successive changes in disagreement. Three contacts give $0\le m\le3$.

Before the first comparison move $p$ by $m$ places around $a$ in the native positive order. The three comparisons then proceed in the usual sequence. The requests and poles come from [ordinary Janus draws](../../janus/law.py), with the same rule for orienting the poles as in Interval. The final pole orientations can differ between arms. No request depends on the count. The opening is ordinary except where the preparer specifies its sign products.

Here are the design constraints. Keep all twelve directions and their pairwise contrasts. Use a proper turn fixing the anchor $a$. Make the actions of different contacts identical, independent of order and nontrivial. The stabilizer contains exactly five rotations. Choosing the nearest positive move gives one particular generator $R_a$. Reversing the orientation or allowing a longer move changes this choice. Preserve the prior contact equation. No fitted angle or logarithmic gap enters the executable. The choice to apply a turn per reversal is supplied.

**Why the product experiment survives.** Let $s_i$ be the raw first sign at slot $i$ and $t_i$ its target. The written first signs are $t_i s_i s_{i+1}$ with cyclic indices. Their product equals the product of the targets. Given the signed directions, the raw signs are fair independent bits under the ideal pole rule. Of eight triples, each of four encodings with the required product occurs twice. Reversing a pole preserves the signed direction and every later angular prediction. Thus the product recurrence and settlement proof are unchanged. The earlier conditional angular kernels do not apply.

Write $z_t$ for the bit of the local written product and repeat the opening at minus one. The local phase bit $g_t=z_t+z_{t-1}$ satisfies $g_{t+1}+g_t=m\bmod2$. The field alone misses the distinction between zero and two or one and three. That is a constraint on an independent detector of the actions.

## 2a · Calibrate before observing the next response

Consider a reader that knows the second signed direction $a$ and withholds the last question and verdict. The last request is uniform. By the [Janus sign probabilities](../../janus/MEASUREMENTS.md#the-full-page), the retained direction has law

$$
\Pr(p\mid a)=(1+a\cdot p)/12,\quad
\mathbb E[p\mid a]=a/3,\quad
\mathbb E[pp^{\mathsf T}\mid a]=I/3 .
$$

The last equality uses inversion symmetry of the twelve directions. The first-sign products do not bias these probabilities. At the opening the first signs are fair independently of the signed directions. Later products depend only on previous products. In particular conditioning on the action count does not select a last direction.

In the single-comparison qubit description this preparation gives
$\sigma_a=(I+a\cdot\boldsymbol\sigma/3)/2$. Its eigenvalues are $2/3,1/3$. Every turn preserves the whole conditional distribution. In the orientation of the native cycle, conjugation by $\sigma_a^{-iu}$ rotates by $u\log2$. One positive place therefore has principal modular parameter

$$
u_*=\frac{2\pi}{5\log2}=1.812944\ldots
$$

This calibration uses the distribution *before* the measured turn. It uses no observed count to fit a speed. Take any proper chart change carrying a fixed reference axis to $a$. Pulling $R_a$ back gives the same one-place turn for all five such chart changes because the stabilizer commutes. In these identified frames the operation parameters add modulo $5u_*$. A single angular record cannot count full cycles. Summing the bounded counts requires retaining the individual operations.

The reader who also knows $p$ has a different preparation. The unconditioned, uniformly oriented mixture is flat. The full journal is classical. Neither determines this same modular clock without the specified restriction. Successive questions reset the direction. Adding parameters of the identified rotations does not assert uninterrupted evolution of a single quantum state or modular flow of a physical ball.

### An independent response at fixed request

Let $r$ be the first signed reply at the next word. At fixed request $q$, its verdict has mean $q\cdot R_a^m p$. If $r=-R_a^j p$, count $j$ is impossible. Otherwise it remains possible. An oblique $p$ has five distinct turns. A direction parallel or opposite to $a$ cannot distinguish them. For the uniform question, $\mathbb E[r\mid a,p,m]=R_a^m p/3$. Thus

$$
\mathbb E[a\cdot r\mid m]=1/9,\qquad
\mathbb E[(R_a^j p)\cdot r\mid m]=
(1+2\cos(2\pi(m-j)/5))/9 .
$$

The axial projection tests preservation and the other two readings distinguish all four counts. Averaging over $p$ before retaining its correlation with $r$ would erase the distinction.

[The held releases](trial.py) give the following mean dot products. The final column is the simultaneous error radius for each of the three means, rounded up.

| Actions | Readings | Axis $a$ | Prior $p$ | Successor $R_a p$ | Radius |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2,248 | 0.13025 | 0.32603 | 0.18610 | 0.07460 |
| 1 | 6,312 | 0.11861 | 0.17501 | 0.32588 | 0.04452 |
| 2 | 6,364 | 0.11132 | −0.06730 | 0.18158 | 0.04434 |
| 3 | 1,972 | 0.12799 | −0.04983 | −0.04476 | 0.07965 |

The incoming projection $a\cdot p$ gives 0.33427 ± 0.02721 on 16,896 readings. With the principal angle fixed this gives 1.807 in modular units, with interval 1.659 to 1.981 rounded outwards. For the thirteen means use radius $\sqrt{2\log(520)/n}$. Under ideal fresh draws the conditional expectation is the displayed prediction given the axis and past before drawing $p$. Each score is in $[-1,1]$. For each separate mean successive blocks use the last comparison of one word and the first of the next. The action classes are fixed by the opening products. Conditional Hoeffding bounds and a union bound give simultaneous 95 percent coverage under these assumptions. Do not treat different scores of one reply as independent. The seeds are deterministic replays.

## 2b · From changes of sign to independent predictions

**Two homes whose products never change.** On the empty opening and on a mark at 0, all twelve products at 40 and 48 are positive. Without the mark they have no reversals. With it they each have two per word from six through eleven. In 24 matched sets the requests agree over the entire chart across all four arms. Pool the 144 late readings separately at each home. The only compatible constant turn count is two with the mark and zero when empty. With the mark, 18 outcomes at 40 and 17 at 48 exclude no turn. Disabling turns or keeping parity only gives zero as the sole answer at both homes. These are repeated preparations. There is no single-shot identification.

**Two disjoint groups.** Use {20, 37, 62, 74} and {42, 46, 48, 64} on eighty homes. Each side has sixteen authors including its direct reports, with no common author. Use only changes relative to each author's opening product and the three signed directions of each test through author position nine. The [passive extension](../tail/README.md) gives $k=Lx$ for opening $x$ and hence all relative histories. The chart and rule are known. With one sign fixed there are $2^{12-1}=2,048$ lifts. Complementing the opening at every home preserves every disagreement.

Each lift supplies the initial disagreements. Add the known changes and the known correction to recover the number of reversals. Remove a lift only if an observed reply was impossible for it. A parity-only action would leave every lift tied since its entire input is known from the relative history. Even fresh repeated releases would give no further discrimination on that interface.

Across eight panels the two readers retain between 2 and 72 lifts after a single free release and between 1 and 12 after a second. By four releases both have the same unique answer on each panel. Eight confirm it. This requires a preparer who can reproduce the sign products from the delivered opening copies. The readers never see those copies. No general four-release guarantee follows.

In four withheld runs per panel, including sign complements, both readers predict the number of actions outside both groups. The authors independently reconstruct the decisions from their direct reports. All 16,896 counts agree. Given the earlier directions and current request no first verdict contradicts those predictions. The same outcomes exclude a still instrument 1,083 times and a parity-only instrument 878 times. These exclusions compare specified settings with the same supplied preparations. A classical device making the same turns remains an exact explanation.

## Replay

From the repository root with the [pinned environment and Collider](../README.md#replay). Python checks full delivery and settlement. The [second implementation](collider.mjs) conjugates a single native face turn with the Collider's sixty frames and checks the authored streams by batch.

~~~sh
python -B -m model.candidate_laws.janus_interval.turn.trial
python -B -m model.candidate_laws.janus_interval.turn.transfer
python -B -m model.candidate_laws.janus_interval.turn.echo
python -B -m model.candidate_laws.janus_interval.turn.paired
python -B -m model.candidate_laws.janus_interval.turn.returns
python -B -m model.candidate_laws.janus_interval.turn.late
python -B -m model.candidate_laws.janus_interval.turn.shared
python -B -m model.candidate_laws.janus_interval.turn.blind
python -B -m model.candidate_laws.janus_interval.turn.survey
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_interval/turn
node model/candidate_laws/janus_interval/turn/collider.mjs "$LDC/docs/kernel"
~~~
