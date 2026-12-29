# Janus Pair

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Can observers change their questions without losing the one disagreement they released?** They can on both tested screens if two comparisons use the same local probe. A forecast that sees just one input sign per home and the contact choices finds every disagreement. Independently drawing the two probes breaks the prediction even though each comparison by itself still has the same probabilities.

There is a price. [Two preparations](MIXTURE.md) that agree in every single Janus comparison give different joint readings. Exact protection here excludes keeping the original qubit description of the input. Preserving even the finite preparation equivalence requires at least 21.11% disagreement on equal inputs at an oblique question.

Janus Pair is an experimental variant of [Janus](../janus/README.md), the reference candidate for the repair law. The final law remains open.

[Two sign sectors](SECTORS.md) · [Measurement constraint](MIXTURE.md) · [Plan](PLAN.md) · [Repair](law.py) · [Readers](reader.py) · [Split probe](NOISE.md) · [Scorecard](SCORECARD.md)

## 1 · Which reading can survive a new question?

The [one-input test](../janus_exchange/READERS.md) loses fresh evidence when observers ask oblique questions. Even keeping all the first signs cannot prevent that loss. Work backwards from a narrower aim. Require one bit that an observer can read from a new page under **every** direction on the twelve-port menu. The reader knows the direction and can read both signs of each comparison. It cannot consult old decisions, a seed or a hidden label.

Write $s(p,u)=\operatorname{sign}(p\cdot u)$. Each comparison uses the [Janus pole distribution](../janus/law.py), with positive weight at all twelve poles. With one input $p$ and a request $q$ off its axis all four sign pairs are possible. Given any two inputs there is a request off both axes. With independently drawn probes, even two inputs on either side can be defeated by one request off all four axes.

Now compare two inputs to the **same** pole. For a known request, the two complete replies reduce to the two input signs and one request sign. Enumerate all $12^2$ ordered inputs. Join two inputs if their possible reports are disjoint at every request. [Exhaustion](test_pair.py) finds exactly 144 unordered edges, all of the form

$$
\{(p,p),(a,-a)\},\qquad p,a\text{ arbitrary}.
$$

Thus every choice of one parallel and one antiparallel input works. No third message can join such a pair. This proves the minimum of two input directions and identifies the distinction for this one-question code, with these probe rules. It says nothing about the minimum over other alphabets, instruments or readers with access to history.

## 1 · What the repair needs

Each home chooses a contact uniformly, using the [same indexed tape and delivery rules](../janus_exchange/law.py) as Janus Exchange. Both inputs answer the same request $q$. Each sends its input sign $x$ and its request sign $y$ over the native contact. The peer sends back the decision $w=xy$. Use subscripts $L,R$ to distinguish the two comparisons. Their product $Z=w_Lw_R$ measures agreement. Two equal input directions give $+1$ and opposite directions give $-1$ on every common probe. Even a general opening gives a pair on one axis after the first page.

At the next question, if the two homes selected each other and their right input signs agree, exchange their left input signs. In every case form the next two directions from the local request, multiplying each by its input sign after the possible exchange and its local request sign. Earlier pages remain unchanged. No location, trajectory or count of disagreements enters the update.

**Why share the probe?** Allow any joint distribution of the two poles given $q$ with the Janus marginals, independent between homes and independent of the inputs. First demand exact retention without exchange for every allowed input pair on one axis. A possible draw $(u,v)$ must obey

$$
s(p,u)s(q,u)=s(p,v)s(q,v)\quad\text{for all }p.
$$

[Testing every draw](test_pair.py) leaves only $v=u$ and $v=-u$ for every $q$. Write $D=y_Ly_R$. The two choices give $D=+1$ and $-1$ respectively. When homes $i,j$ exchange, the relative sign of the next input at $i$ is $Z_jD_iD_j$, by substituting the received left sign and using equal right signs. Universal transfer therefore requires the same convention at both ends. If a pair of supported draws can differ in convention, choose each prior right input along its local right pole, and the two left inputs respectively parallel and opposite to their right inputs. Both right signs are positive and the disagreement fails to cross. The [counterexample check](test_pair.py) covers every pair of surviving draws.

For this fixed exchange, arbitrary questions and independent local draws, perfect retention and transfer force a common pole up to a single fixed inversion convention. The executable takes $v=u$. This is a conditional constraint on engineering the comparison. The requirement of perfect retention itself is a design choice.

## 2a · Fresh transport

On the common probe $D_iD_j=1$. At an exchange the next relative decision at each home is its partner's old decision. Else it is its own. This is true on **every** question sequence, including different directions at neighbouring homes. The number of negative decisions is conserved. The change at a home equals the incoming negative indicator minus the outgoing one on the selected pair. No other home changes through that pair.

The right input sign is fair at each fresh comparison by inversion of the pole. Thus a particular contact exchanges with probability $1/18$ under the independent choices. The [single-disagreement transition law](../janus_exchange/README.md) is $K=(15I+A)/18$ with $A$ the contact adjacency. A known contact sequence of mutual choices with equal right signs determines the forecast address. The experiment hides all left signs, request signs and decisions until that forecast is fixed.

Each home starts with one randomly chosen direction used twice, except for one reversed left input at the named source. Questions change independently and uniformly at all homes, including the source. These are fresh simulations of the complete OPH variant. [Release books](release.json) give the native atlas and journal hashes, exact starting seeds and every trace.

| Homes | Source | Runs | Moves / opportunities | Never moved | At source at two | Reached at least two contacts away |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 0 | 64 | 43 / 320 | 30 | 50 | 6 |
| 20 | 7 | 16 | 13 / 80 | 7 | 9 | 2 |
| 80 | 0 | 64 | 113 / 704 | 12 | 42 | 25 |
| 80 | 7 | 16 | 37 / 176 | 3 | 10 | 11 |

All 78,400 next relative decisions agree with the forecast from the preceding pair of pages. On Level 1 with seed 14185100 the negative follows 7, 5, 5, 14, 15, 14, 14, 15, 15, 15, 15, 15. The first-move probability per opportunity is $1/6$ and the return probability at two is $19/27$. These are model probabilities. The same seeds recur across sizes and controls. The exact transfer identity supplies the forecast without fitting a rate to the table.

In sixteen controls at each size, disabling exchange froze the negative at 0. No reversal gave no negatives. Two adjacent reversals remained two, including 4 and 8 mutual encounters respectively. The measurements cannot distinguish interchange of two equal signs. With unrestricted opening directions the first comparisons produced 155 and 634 negative decisions across the sixteen runs at the two sizes. Their counts also persisted.

## 2b · Who can check the transfer?

Every home receives the preceding three neighbouring reports before writing the next page. It can forecast its own relative sign. On Level 1 the [two disjoint groups](../janus_exchange/readers.py) separately reconstruct all proposals and right input signs through version ten. They obtain the same forecasts and the same new decisions through eleven using their own journals. The last receipt provides the direct copies of the final comparisons. These groups read copies of the same events. They are separate witnesses to agreement, so counting them twice as statistical trials would be wrong.

The [settlement argument](../janus_exchange/README.md) applies unchanged to the two-page report. It uses exact first-page shells, indexed local randomness, only earlier versions, immutable entries and equal coverage radii 5 and 11. [Independent replay](audit.py) shares the choices and atlas, calculates signs by adjacency and checks simultaneous disjoint exchanges, every hand count, first delivery and received page. [Schedule checks](test_pair.py) use low, high and random ready orders with settings varying across homes.

The masked predictor and the full local forecast have different jobs. The former locates a released difference from a known preparation. The latter uses both decisions from earlier pages to predict the next decision. The [split test](NOISE.md) separates the two.

## 2b · Can the sign change an independent clock?

[Source test](feedback.py) · [Results](feedback.json) · [Two shared events](../../../paper/screen_microphysics_and_observer_synchronization.tex#L1767-L1803) · [Third comparison](../../../Lean/Time/ClockComparison.lean#L168)

On eight Level 1 screens starting at seed 14189000, compare the ordinary opening, a left reversal at 0, one at 4 and both. Leave the right preparations and question protocol unchanged. In a separate projection retain every right page, proposal, sender, delivery and local count. Exclude left signs, decisions and their copies. These are independent **of the intervention**. The two comparisons may share noise.

With identical draws, the right input after every exchange is its own last decision times its request. Induct on the preceding pages. Every projected reply agrees, and first deliveries, waits and hand counts agree since their rules use the same contacts and coverage. This is a calculation on the law. Because the draws have the same distribution in every arm, the full projected distributions agree also in experiments with independent draws. No statistic of that instrument can distinguish these sources. The result requires questions chosen independently of the left signs or by the same policy on right histories. A reader that sees both comparisons can detect the sign.

On the shared tape the relative signs at every version are a permutation fixed by the right reports. Hence $Z_{00}-Z_{10}-Z_{01}+Z_{11}=0$ at every home. The replay checks all 7,680 instances. The double release changes exactly 24 decisions per book over twelve counts, so the intervention did reach the joint reader. Nonlinear functions of two recorded signs need not have zero mixed difference. This excludes a change in the independent readings from these releases. It leaves other source definitions and other laws open.

**Clock comparison.** At each contact both homes record the same comparison once they have their own and the other's preceding right pages. Match the ordered pair of pages including addresses without using clock labels. Select the first two comparisons and reserve the last at the lower address. Leave the match unresolved if any selected key occurs more than once in the book. Use the first two local count pairs $(x,u),(y,v)$ as anchors. For the last pair $(z,w)$ test $(z-x)(v-u)=(y-x)(w-u)$. At homes 0 and 4 on the first screen the pairs are $(1,1),(2,2),(12,12)$. Across the eight screens, all three selected comparisons matched uniquely at 956 of 960 contacts and passed the test. Each fails if the last reading on just one side increases by one. At the four unresolved contacts a selected key occurred twice. Two of the 956 had repeats only among the unselected comparisons. The intervention arms repeat the projected records and add no clock trials.

The delivery convention enforces these synchronized comparisons. Replacing both counts by their squares also passes every matched test. No value for the duration of a wait or the division between travel and processing follows. In particular a positive agreement test supplies no gravitational response to the released sign. A candidate for such a response must change an independently readable clock, return or trajectory when the source changes, or establish that change through a finite implication on the same law.

## What remains open

A classical sign carried by random exchanges accounts for all the protected readings. Indeed on a fixed screen every eigenvalue of $K$ lies in $[2/3,1]$ by symmetry and degree three. The ensemble mean of this reading has only stationary or decaying modes. It supplies no oscillation frequency to identify with rest energy. Each marginal comparison still follows the Janus probabilities, while the joint instrument uses a supplied correlation. [The fresh replies](SECTORS.md) after launch have a minimal four-dimensional trace representation with two qubit blocks. Including arbitrary openings requires dimension at least seven. No quantum error correction follows.

The books stop after coverage. Motion on these contacts establishes no three-dimensional path, proper duration or persistence at arbitrarily late tests. Charge, spin, statistics and a calibrated response to a source remain open. The negative decision has no assigned species.

## Replay

Run from the OPH root with the model environment and assertions enabled.

```sh
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_pair
```

For receipts run `python -B -m model.candidate_laws.janus_pair.release` and substitute `split`, `noise`, `mixture`, `sectors` or `feedback` for the other experiments. Each receipt records the atlas SHA-256 and the hash of the sequence of binary journal digests as in the [delivery rule](../janus_exchange/README.md). The [control order](release.py) is ordinary, adjacent pair, exchange disabled, unrestricted. These are new local OPH runs, separate from the Janus reference runs.
