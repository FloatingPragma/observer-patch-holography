# A frequency in the differences between three corners

**Archived on 24 December 2026.** No excitation that moves after release was shown on this law. See [the archive](../README.md#hinge).

[Plan](PLAN.md) · [Rule](kernel.py) · [External reader](read.py) · [Frequency reader](edge.py) · [Proof](FREQUENCY.md) · [Tests](test_corners.py) · [Scorecard](SCORECARD.md)

**On Levels 1, 2 and 3, observers can measure a nonzero lower frequency of the corner differences.** In units of two arrivals the cosine is $19/25$. The signal at that edge has a fixed spatial profile. The pattern cannot travel as a whole. A phase in arrivals still needs a physical clock. The final law remains open.

Hinge Corners is an experiment on a change to the free packets of [Hinge](../hinge/README.md). [Hinge Turn](../hinge_turn/README.md) found four minima whose curvatures differ from a common speed. Here we ask for the same spatial operation on two measured signals. We obtain it locally on a regular patch for a second difference in receipt counts. [Squared principal frequencies still give different slopes](FREQUENCY.md#one-spatial-operation-and-two-frequency-tests). Unison Spindle and Loom remain the reference and control.

The [single-release calibration](../hinge_pairs/LINK.md) recovers the same response of $1/5$ at every home on Levels 0 through 3. The [control readings](link_single.json) include 13,600 withheld totals. [Late reports](../hinge_pairs/LATE.md) also recover the contacts and relative origins in [four separate trials](late.json). [One byte per lane](../hinge_pairs/BYTE.md) suffices on [fresh openings](byte.json).

The [ring test](../hinge_pairs/RINGS.md) transfers the recovered surface across [changes of opening](rings.json). The response stays constant on this control.

[Changing the routing](../hinge_pairs/TURN.md) keeps 50,400 raw sums identical. In [both actual releases per level](turn_routing.json) the measured differences distinguish how the slots are joined.

On [two simultaneous switches](../hinge_pairs/SURVEY.md) every one of twenty receivers identifies both rings. The [control records](survey.json) meet the same finite survey test. This leaves physical depth open.

[Arrival counts](../hinge_pairs/FRONTS.md) between distant rings are predictable from three senders. [The control](fronts.json) records an extra delivery in 72 directions per level.

The [erasure test](../hinge_pairs/RETENTION.md) also recovers the [control balances](retention.json) from neighbouring receivers. Each [control history](memory.json) also tests the [minimum affine memory](../hinge_pairs/MEMORY.md).

## 1 · What is changed?

Keep the Hinge opening and the rooted tree of corner repairs. Start after settlement. At each of the three corners of a home count the writes to the two incident sides, including their opening signs. The home keeps three local counts even when other homes touch the same corners.

Each corner exchanges one word across each of the three sides. A side identifies its two shared endpoints and pairs the two remaining corners. It carries the repaired sign of the sender. Each corner also sends one word to each of the other two corners at home, with sign plus to the next and minus to the previous in cyclic order. This adds internal memory and triples the external words. It supplies no hand frequency.

Initialize the five inputs of a corner with its count. At each send return twice the sum minus five times that lane's input, with the specified sign. Advance after receiving one word on every lane in order. The return is five times reflection in the mean, so division by five per arrival preserves total squared norm on complete cuts of equal ordinal. The raw integer words grow in precision. As in the [Hinge protocol](../hinge/LOCAL_PROTOCOL.md), with reliable ordered delivery, fair service and simultaneous local dispatch to all lanes, induction on the local ordinal fixes the replies. The internal copies for the next send travel only within a home. No common duration between arrivals is assumed.

## 2a · Recover the internal mean from external reports

A home and its three neighbours associate a send with the corresponding returns by lane and ordinal. Initial counts are positive, so each first receipt gives the sender's sign. Let $x_i$ be a word delivered at the home and $y_i$ the next return reported by neighbour $i$, with that sign removed. At a given corner all three pairs satisfy $y_i+g x_i=2g z$, where $z$ is the raw five-word mean. The [calibration](read.py) finds $g$ by differencing two unequal first inputs and their replies and checks every other pair. Each release gives $g=5$.

After this calibration each neighbour supplies a copy of the same mean. A majority corrects one wrong report at each comparison if local inputs, matching and calibration are intact. The [smallest run](observations.json) checks all 1,380 means at the twenty homes with each neighbour in turn giving a damaged return. This is a classical comparison of journals. It neither recovers a dropped packet in the running law nor implements quantum error correction.

## 2a and 2b · Predict a different sphere

**Fit on Level 2.** On opening 14130242, home 0 uses its three means and reports of homes 64, 35, 2, 1, 48 and 19. The experiment supplies the panel two contacts away in shuffled order. The [fit](read.py) sees the seven histories after calibration, without paths, signs or transport matrices. For each of three outputs at $t+2$ it fits all 24 coefficients on the centre at $t-2$, the centre at $t$ and the six other triples at $t$. The 48 rows at $t=3,\ldots,50$ have rank 24. All sixteen later triples agree in a rolling check.

The [recovered matrices](observations.json) give $-625I$ at the earlier centre. At the present centre the diagonal is 30 and both off-diagonals are 4. Thus the sum has coefficient 38 and the two differences have coefficient 26. Each other matrix is four times a signed permutation. All six agree with the paths checked after the fit.

**Predict on Level 3.** Change to opening 14130243, root 7 and reversed tree priority. Give the reader the new paths, endpoint correspondence and first signs. Use the learned central matrices and the magnitude of the neighbour coefficient. From the first four triples at every home predict the next twenty recursively. The reader receives no later inputs. Test the proposal that differences also have central coefficient 38. Separately execute a control which pairs equal slot numbers across sides, ignoring the shared endpoints. Give the reader the control's actual pairing.

| Release and prediction | Correct sums | Correct pairs of differences | Correct triples |
|---|---:|---:|---:|
| Matching endpoints, learned rule | 25,600 | 25,600 | 25,600 |
| Matching endpoints, equal coefficients | 25,600 | 15 | 15 |
| Equal slots, learned rule | 25,600 | 4 | 4 |
| Equal slots, equal coefficients | 25,600 | 4 | 4 |

The sum alone misses both changes. These are counts of exact comparisons within each release. They share inputs and have no interpretation as independent trials.

## Is the frequency edge visible?

On fresh openings the [frequency reader](edge.py) solves for weighted corner differences whose external signed sum vanishes. It uses first signs and slot correspondence. It then projects the measured triples onto those directions. The choice of detector uses the [prediction of the operator](FREQUENCY.md). The temporal coefficients are inferred separately from the readings.

| Level | Opening | Dimension | Homes per chosen detector | Correct later even readings | Correct later odd readings |
|---|---:|---:|---:|---:|---:|
| 0 | 14130244 | 0 | none | — | — |
| 1 | 14130245 | 20 | 32–48 | 240 of 240 | 280 of 280 |
| 2 | 14130246 | 20 | 288–297 | 240 of 240 | 280 of 280 |
| 3 | 14130247 | 20 | 1,250–1,259 | 240 of 240 | 280 of 280 |

**One failure of the initial reader.** Two of the twenty Level 1 detectors have zero on every even arrival. Their first four even readings cannot identify a frequency. Both respond on odd arrivals. The revised reader retains these cases and uses the common rule inferred from the other directions. The first four even readings of every informative direction on each sphere give the same recurrence. With $r$ the raw projection it is

$$
r_{t+2}=38 r_t-625 r_{t-2}.
$$

Predict the rest recursively, using only two initial values on the odd stream. A zero-frequency alternative at the inferred gain replaces 38 by 50. It matches just the 24 silent even comparisons on Level 1 and none on Levels 2 and 3. The [records](gap.json) count directions in the chosen basis. Twenty coordinates of one oscillation do not identify twenty species.

**Resolution.** The data are exact integers. The lag coefficient gives gain 25 per pair of arrivals, consistent with the measured return factor. Thus $\cos(2\theta)=38/50$. With the gain fixed, three consecutive even readings $a,b,c$ give $(c+625a)/(50b)$. For the first Level 1 detector they are $-38,-194,16378$. Even allowing one unit of absolute error on each of these **projected sums**, the cosine lies between $6746/9750$ and $7998/9650$, excluding one. This does not cover frame errors or detector alignment. The frequency is determined up to sampling aliases.

**What this resolves.** The two readers measure the same frequency coefficient by different comparisons. The exact profile and the [obstruction to a change in propagation caused by the opening](FREQUENCY.md#changing-the-source) limit its use. The measurement requires a network of observers with matched ordinals. Independent proper clocks, a moving species, its mass and a gravitational source remain open. No signed quantum update was used.

## Control for the storage test

With no extra memory, the [comparison of two local channels](pair_rates.json) gives the same coefficient wherever measured. The [pulse control](pair_pulse.json) shows no extra rotation. All six [single-home measurements](pair_clock_14130252.json) give the same two rates. The [spatial control](pair_balance_14130254.json) gives a squared gap of three in the [same spatial units](../hinge_pairs/BALANCE.md). The [distant stations](remote_14130257.json) recover the same threshold from a pulse [without the source readings](../hinge_pairs/REMOTE.md). The [crossing control](crossing_14130260.json) keeps the same amplitude downstream after [editing the tree preparation](../hinge_pairs/CROSSING.md). See the [Hinge Pairs apparatus](../hinge_pairs/README.md) for preparations and replay.

## Replay

~~~sh
python -B -m model.candidate_laws.hinge_corners.read
python -B -m model.candidate_laws.hinge_corners.edge
python -B -m pytest -q model/archived_laws/hinge_corners
~~~

[Panel receipts](observations.json) and [frequency receipts](gap.json) give SHA-256 for each complete run. The digest takes the concatenated compact JSON integer arrays of arrivals in home, corner and lane order, external lanes first. The exact local execution uses one corner repair at a time. An independent array replay uses endpoint names and final sign changes. It checks every external and internal word. Only external reports enter the readers. The frequency runs use root 0, ordinary priority and 33 arrivals. The control in the panel receipts has its own digest.
