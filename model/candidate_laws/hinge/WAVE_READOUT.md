# Two repairs can cancel in a single received word

[Hinge](README.md) · [Scorecard](SCORECARD.md) · [Reader](wave_readout.py) · [Tests](test_wave_readout.py)

**Observer 12 reads the word from cell 4 on its second tick.** In one setting, repairing either of two links alone changes that word by −6. Repairing both changes it by −12. With the other setting the two changes are −6 and +6. Together they give zero. The first detectable change on this link moves to tick three. These are exact readings on the 20-cell screen.

This test runs the settlement and free wave of Hinge, a research candidate. The final law has not been found. The questions are 2a, interference and reversible evolution in the received words, and 2b, which signal arrivals listeners can predict together. The experiment gives a discrete propagation law. It leaves physical distance and the duration of a tick open.

## Two signals and one listener

Each cell receives an integer from each of three neighbours. Completing the triplet advances its own clock by one tick. Tick zero names the local launch. The tests identify a packet by its sending and receiving cells and its ordinal on that link.

Name the five cells around corner zero $a,b,c,d,e$ in order, starting at cell 0. The third neighbour of d, outside the ring, is listener f. On Level 0 these names stand for 0, 1, 3, 4, 2 and 12. The left source is link b–c. The right source is link a–e. Both belong to the repair tree at its root.

Use the [settled signs](law.py) of opening seed 321 to prepare a blank. Write $s_{ij}$ for the sign on transmission from i to j. Choose $s_{ab}=+1$ and either equal or opposite signs $s_{cd},s_{ed}$. The preparation can reverse the signs on all three links at a or at e. Each affected corner sees two reversals, so its vote stays positive. The launch counts stay positive too. This changes the relative sign of the two arrivals. The two settings give relative phases zero and $\pi$ for real waves.

Within each setting run four complete openings. Start with the blank signs, reverse the left source alone, reverse the right alone, or reverse both. Settlement repairs exactly the selected links. Each repaired link adds one count at each end. Every run within a setting therefore uses the same signed propagation after release. No further drive acts. The test checks the repairs and the equal final signs. It predicts the combined reading from the blank and the two singles **before** executing the combined opening.

| Relative sign | Blank | Left | Right | Predicted both | Recorded both | First detection with both |
|---|---:|---:|---:|---:|---:|---:|
| Equal | −27 | −33 | −33 | −39 | −39 | 2 |
| Opposite | 9 | 3 | 15 | 9 | 9 | 3 |

The four columns of measurements are the raw words at listener 12 on tick two. The squared change from the blank is 144 or 0. Adding the two squared changes independently predicts 72 in both settings. The distinction occurs in one transmitted word, before the listener averages its three inputs. This establishes interference of the signed packets. A classical linear wave also gives this comparison.

### Why the first detection changes

At tick one the two changes in d's incoming words are $3s_{cd}$ and $3s_{ed}$. Its word from f is unchanged. By the [packet step](law.py#L113-L126), the combined change on f's link from d at tick two is

$$
 6s_{df}(s_{cd}+s_{ed}).
$$

For either setting, $s_{bc}s_{cd}=s_{ae}s_{ed}$ because the corner vote and $s_{ab}$ are positive. At tick two, b and a contribute through c and e to d. Its input from f has no change, since no source touches f. Thus at tick three f reads a change of

$$
 12s_{df}(s_{bc}s_{cd}+s_{ae}s_{ed})=\pm24 .
$$

There is a detector **on f's own record**. In the blank every launch count is three. Every word at tick one is a multiple of nine, and integer evolution preserves this property. Count to the first word from d that is not divisible by nine. With both sources active, f detects the change at tick two for equal signs and at tick three for opposite signs. This uses no second run at detection time. Silence at tick two cannot distinguish a blank from cancellation. The distinct inputs at d and the following receipt at f decide it. The two settings have the same path lengths. A difference in the detection tick alone cannot calibrate a travel time.

## Prediction from earlier receipts

Let $x_{ij}(t)$ be the integer received by i from j divided by $3^t$, and $m_i(t)$ the mean of the three normalized words. Put $(Sm)_i=\sum_{j\sim i}s_{ji}m_j$. The signs come from the first arrivals, since all launch counts are positive. The wave step gives $x_{ij}(t+1)=s_{ji}(2m_j(t)-x_{ji}(t))$. Substitute the return word using $s_{ji}s_{ij}=-1$ and average the result.

$$
\begin{aligned}
 x_{ij}(t+1)&=2s_{ji}m_j(t)+2m_i(t-1)-x_{ij}(t-1),\\
 m(t+1)&=m(t-1)+\tfrac23 S m(t).
\end{aligned}
$$

Two successive means per cell therefore predict all later means on a fixed signed screen. For the equal launch on the three lanes, means 1 and 2 give $m(0)=m(2)-2Sm(1)/3$. This fixes $x_{ij}(0)=m_i(0)$ and $x_{ij}(1)=s_{ji}m_j(0)$, hence each later word. This comparison pools the first signs and two means from the cells. Every subsequent application needs only local and neighbour readings. The pooled data are not delivered to any one listener by the experiment.

A second prediction uses paths. Let r be the fewest links from any changed launch count to a listener. Its incoming words agree with the blank before tick r. For $r>0$ the mean difference at that tick is

$$
 \tfrac12(2/3)^r\sum_{p}\prod_{ij\in p}s_{ij},
$$

where the sum runs over shortest paths from the changed cells. At distance one, each unit change contributes a signed third to the mean. At the next distance only the neighbouring term of the recurrence contributes, which proves the formula by induction. Group the terms by the last link and multiply by three for the individual normalized words. This gives a signed prediction even where the first response cancels.

The [tests](test_wave_readout.py) check the earlier zeros and the first eligible triplets in the paired releases on Levels 0 through 5. The experiment uses the positive vote at every corner, including those with six cells. In all four preparations at both signs the two-mean prediction reproduces every directed integer at ticks 3 through 8. Shifting the predicted means by one tick fails. The same reader also predicts ticks 3 through 8 of both [20-cell reference histories](records/reference_20.json) from the received signs and sums alone.

## What can be reversed

For a single triplet let $J$ be the three-by-three matrix of ones. The local integer step is $K=2J-3I$, followed by a signed exchange of slots. Since $J^2=3J$, $K^2=9I$. Undo the exchange, apply K and divide by nine. This exactly recovers the previous integers on the image of the step. Losing one unit in a word breaks divisibility in the inverse test. After normalization $K/3$ is an orthogonal reflection. The signed exchange is orthogonal too, so the sum of squared normalized words is conserved. The exact run starts with counts at most six. Each step grows the largest absolute word by a factor of at most five. Eight steps fit in signed 64-bit arithmetic. This proof does not reverse settlement, undo a signed memory check or bound the storage needed for unlimited time.

## Scope in the scorecard

- **OPH-04.** The packets give reversible discrete evolution and a phase-sensitive comparison. The [continuous flow theorem](../../../Lean/Dynamics/StoneConverse.lean#L749-L761) needs a continuous real-parameter group of star automorphisms on a full matrix block. Even on an auxiliary complex extension of the packet space, adding integer multiples of $2\pi$ to the eigenphases of the normalized step leaves every integer tick unchanged. Identifying the physical algebra, continuous flow and time parameter requires further readings.
- **OPH-09.** The first arrival and its cancellation are distinguished on a named link. To infer elapsed times, compare shared events on independently calibrated clocks and separate local processing from transmission. [Clock comparison](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1676-L1689)
- **OPH-11.** The scalar propagation rule is exact at every tested refinement. The same number of links need not have the same physical length across levels. The [quiet patch theorem](../../../flagship/from_observer_consensus_to_standard_physics.tex#L986-L1028) requires its own field observables, preparation, scaling and correlation limit. The two incident signals here do not establish independent transverse currents on measured bearings or a quantum field in three spatial dimensions.

From the repository root, run the comparison and its controls with

```sh
python -m model.candidate_laws.hinge.wave_readout
python -m pytest -q model/candidate_laws/hinge/test_wave_readout.py
```
