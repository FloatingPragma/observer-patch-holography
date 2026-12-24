# Which repairs can a Hinge observer read from the wave?

[Hinge](README.md) · [Scorecard](SCORECARD.md) · [Detector](reversal_readout.py) · [Tests](test_reversal_readout.py)

**Cell 4 can tell whether zero or two of its links reversed, even though both give the same parity.** It needs one signed integer from one neighbour. In the [20-cell record](records/reference_20.json), take cell 0 as the sender. Count triplets of arrivals at cell 4 from the start of the free wave.

| Opening | Fourth word from 0 | Eighth word from 0 | Reversals touching cell 4 from either word | Links checked against the opening |
|---|---:|---:|---:|---|
| 321 | 75 | 16,563 | 0 | None |
| 881 | −51 | −67,083 | 2 | 0–4 and 3–4 |

Subtract three from the received word and take the remainder on division by four, using remainders 0 through 3. For example, $-51-3=-54$ has remainder 2. The detector uses the word and its position in the sequence. The opening signs and the repair log are withheld until the check.

## 1 · What the repair preserves

Fix the corner tree and the vote targets in [the repair rule](law.py). Visit each corner after its children. For each nonroot corner the link to its parent reverses exactly when an odd number of corners in its subtree began off target. Indeed, a reversal within the subtree switches two votes. Only the parent link can switch one. This determines each decision independently of the order between branches. The root reaches its target when the initial number of disagreements is even.

Each cell receives three initial sign writes and one extra write per incident reversal. Write $d_h$ for the number of these reversals at cell $h$. A tree cannot contain all three sides of its triangular cell, so $d_h$ is 0, 1 or 2. The three starting words are each $q_h=3+d_h$.

**Finite result.** Keep the settled signs fixed. Use exact integers and the free step with one receipt per neighbour and no further input. At every positive multiple of four, any one arrival $y$ at $h$ gives

$$
d_h=(y-3)\bmod 4.
$$

To prove this, write $T$ for one step on the directed words. The response on side $k$ is $s_k(2\sum_j x_j-3x_k)$ for the incoming triplet $x$ and sign $s_k$. Modulo two this returns $x_k$ to its sender. Swapping the ends twice gives the identity modulo two. For integer matrices $B,C$,

$$
T^2=I+2B,\qquad T^4=I+4(B+B^2)=I+4C,\qquad T^8\equiv I\pmod 8.
$$

Thus every fourth arrival repeats its starting word modulo four. The proof applies to either [vote target](run.py) and any screen under these hypotheses. The record needs a known start and complete arrivals. The triplet count is a local clock for this comparison. The theorem presumes adequate integer precision at each step.

**Locality.** Holding the settled signs fixed, an arriving triplet depends on the preceding triplets at its neighbours. By induction an initial count change can affect a cell after $t$ steps only if a path of at most $t$ links connects them. This bound concerns the free wave. Settlement uses the supplied tree and can carry a vote across an entire branch. [OPH-01](../../candidate_laws/REQUIREMENTS.md#L35) also asks for local progress and delivery under the allowed schedules. The argument covers the specified order within each branch and complete packet steps.

## 2a · Controls on the local reading

The [matched test](test_reversal_readout.py) settles Level 5 from seed 321 and uses those signs as a blank opening. It reverses selected links **before** running the repair again. All four preparations settle to identical signs. Cell 0 reads the following triplets in the eighth exchange.

| Changed links in the opening | Cell 0 receives | Local count of reversals | Cells with any word different from the blank at exchange 8 |
|---|---|---:|---:|
| None | 9315, −9549, −12717 | 0 | 0 |
| 0–1024 | 9204, −8124, −10572 | 1 | 97 |
| 0–2048 | 11460, −8124, −12828 | 1 | 97 |
| Both | 11349, −6699, −10683 | 2 | 107 |

The last column compares separate executions. The observer needs no blank run to decode its own count. At both 4 and 8 only the endpoints of the selected links report excess counts. Changing the selected link changes the second endpoint. A wrong clock can spoil the reading. Treating the second arrivals as fourth arrivals gives 24 errors in 60 words for reference opening 321 and 36 in 60 for 881. Both totals include impossible counts of three, which the detector rejects.

**Reading a normalized mean.** In the [run format](run.py), the mean $m$ is the sum of the three incoming integers divided by $3^{t+1}$. Their sum is $3q_h\equiv-q_h\pmod 4$ at $t=4,8$. Use

$$
d_h=(-\operatorname{round}(3^{t+1}m)-3)\bmod 4 .
$$

The scaled error must be less than half a unit. [The tests](test_reversal_readout.py) compare the result from the stored precision of the mean with each exact incoming word, for seeds 321 and 881 on Levels 0 through 5 under both targets. These seed labels refer to [the generator in this folder](law.py). The 20-cell reference uses the openings and numbering in its own record.

## 2b · When the cells can identify every reversed link

Suppose observers can compare counts for the same preparation and know the repair tree. Join two cells whenever their shared side belongs to the tree. Each cell has at most two such neighbours. Each connected group is a path, an isolated cell or a cycle. Write $x_e=1$ if link $e$ reversed and 0 otherwise. Both ends count the same reversal, so $d_h=\sum_{e\ni h}x_e$.

**The free wave identifies the reversed links for every opening if and only if this graph has no even cycle.** Here every assignment of opening signs is allowed. The observer group has a fourth arrival from each cell and the same known tree.

On a path the count at the end gives the first link directly. Subtract that link from the next count and continue. On an odd cycle, alternate addition and subtraction of the counts around the cycle. The result is twice the bit for the link joining the last and first cells. The path calculation gives the rest.

For the default tree rooted at corner 0 on Levels 0 through 5, the tests find paths of at most four cells and one pentagon. Each endpoint can therefore identify its incident reversals with comparisons reaching at most two links away. The tests recover every one of the 2,048 choices of tree links on one settled 20-cell background. In the two reference openings they recover all five reversed links in each case, including 8–17, from fourth arrivals and separately from eighth arrivals.

**Counterexample.** On an even cycle, start with settled signs. Reverse alternating links in one opening and the complementary links in another. Each selected set is a subset of the tree. Repair reverses exactly those links, by the subtree argument. Both preparations end with the same signs and one extra count at every cell of the cycle. Their entire free waves agree by determinism. The [six-cell test](test_reversal_readout.py) realizes both preparations on Level 1 with root 12. The two repair histories remain distinguishable to observers holding the original sign writes.

The side calculation describes what observers can infer by pooling their readings. The packet test supplies the correspondence between the cells and the tree. It does not execute a protocol to collect their reports.

## What this gives the particle test

[OPH-18](../../candidate_laws/REQUIREMENTS.md#L56) asks for repeated distinguishability after release. The exact wave preserves a localized reading of the preparation even as the other readings spread. A stationary memory of the initial repairs explains this result. To establish free motion, observers must identify the same excitation at a different location after release without selecting its destination in the preparation. The experiment uses the settlement and wave of Hinge. It makes no use of the [signed check](memory.py).

From the repository root run

```sh
python -m pytest -q model/archived_laws/hinge/test_reversal_readout.py
```
