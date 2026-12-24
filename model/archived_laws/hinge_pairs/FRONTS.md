# Can receivers infer a distance from the first changed word?

[Plan and failures](FRONTS_PLAN.md) · [Reader](front_reader.py) · [Trial](front_trial.py) · [Checks](test_fronts.py) · [Pairs](fronts.json) · [Corners](../hinge_corners/fronts.json)

**2a and 2b · OPH-09 and OPH-10.** The twelve stations can predict one another's first changed readings to within one delivery using three senders. A comparison of signed paths predicts the exact arrival and the first two possible lane sums in every test. These results concern Hinge Pairs and the Hinge Corners control on three bookings. The final law remains open.

## What the station sees

Take the [same kind of switch](SURVEY.md) on new complete screens. Reconstruct the partners from one [late byte](BYTE.md) per lane per delivery on a blank. Select the twelve five-sided rings. Switch each ring in turn. At each other ring record the first local ordinal where at least one of its five homes receives a different word from the blank. Summing the three slots on each lane gives the same first ordinal in all 792 comparisons. This requires matched starts, the same deterministic preparation apart from the switch, ordered local deliveries and exact words.

| Level | Seed | Contacts between rings | Pairs first changes | Corners first changes |
|---|---:|---|---|---|
| 1 | 14130302 | 2, 5, 9 | 2, 5 or 6, 9 | 2, 6, 10 |
| 2 | 14130303 | 6, 13, 21 | 6, 13 or 14, 21 | 6, 14, 22 |
| 3 | 14130304 | 14, 29, 45 | 14, 29, 45 | 14, 30, 46 |

The receipts identify every participating home, the root and the priority. Each matrix row gives one switch and each column a receiving ring. The diagonal zero is a convention. The trace SHA-256 takes the binary kernel digests of the blank, the senders requested by the exact test in order and the remaining senders in increasing order. The independent array execution checks every group against the local integer repair.

## Three senders and nine held releases

Take the angular comparison from the first survey as a hypothesis. Give the reader only reports of changes from one sender. Try three classes in increasing order, five near, five intermediate and one opposite. Use products $c,-c,-1$ with $c=1/\sqrt5$ from the earlier calibration. Choose the next two senders so all three have product $-c$ in pairs. Two senders still leave four pairs of indistinguishable labels. Swapping labels in one such pair preserves those two rows and changes a held prediction.

Let $H$ be the three reported rows in product units. Their shared block $M$ has unit diagonal and off-diagonal $-c$. It is positive definite since $1-2c>0$. Require $H^TM^{-1}H$ to have unit diagonal and only allowed products, then convert it to arrival counts. This procedure sees no graph. The three senders cover 33 directed reports. The other nine cover 99, including 72 between stations neither of which sent during calibration.

* The exact test predicts every held reading on Corners. On Pairs it fails during calibration on Levels 1 and 2. The [revision](FRONTS_PLAN.md) keeps both failures and tolerates a spread of one. Its point predictions miss eight and one of the held counts respectively. Each miss is by one delivery.
* On the reserved Level 3 opening the original test succeeds on both laws. Each predicts all 99 held readings exactly. The previously announced graph counts also hold. On every screen the three inferred classes agree with those of the shortest contact distances.
* A different detector can lose the directions. On Levels 1 and 2 take the single-switch changes on every home outside the rings at arrivals 9 through 12. Center these twelve rows and form their raw overlap $K$. Write the predicted Gram matrix as $G=D+cE$ with integer matrices. For the subspace to be invariant $K$ must commute with $G$ since $G/4$ is its orthogonal projector. Check the two rational coefficients separately. All four raw overlaps fail. These data do not select one common space for arbitrary comparisons of amplitudes.

## Why the first count can move

Let $d$ be the least number of contacts from the switched ring to the receiving ring. Use only a pilot's first two groups and its reconstructed contacts. [Recover](LINK.md) gain $g$ and response $h_j$ locally. Write $X_{ij}$ for the first lane sum received at $i$ from $j$. For switched homes $S$, calculate

$$
v_{ij}(1)=-2 X_{ij}\,\mathbf{1}_{j\in S},\qquad
v_{ij}(t+1)=\operatorname{sign}(X_{ij})\,2g h_j\sum_k v_{jk}(t).
$$

**Claim.** At every destination lane the switch displacement is zero before $d$ and equals $v$ at $d$ and $d+1$.

The [change of frame](SURVEY.md) reduces the outside reading to propagation of minus twice the launch on $S$. A path that reaches the other ring within $d+1$ deliveries cannot reverse a contact immediately. Removing those two crossings would give a shorter path than $d$. It can spend at most one delivery inside a home. For a single internal visit, the two opposite directions of each pair contribute equal and opposite sums across slots. The corner turn permutes those slots, preserving each sum. This cancellation also holds for a first internal step on the replicated launch. The next external send weights the two contributions equally. Thus only forward external transmissions remain. For those, the subtracted input of the reflection would immediately return to its sender and cannot contribute. The mean gives exactly the factor in the recurrence. Beyond the stated orders both arguments can fail.

The calculation predicts **11,880 lane sums per law**, including zeros, and all 396 onsets per law. It uses no switched readings for its coefficients. On Pairs a uniform response misses 56, 70 and 72 onsets. Dropping signs misses 16, 2 and 0. On Corners dropping signs misses 72 per level. Equalizing launch magnitudes alone preserves the onsets in these runs. The changes to coefficients are comparisons in the calculation. Only the two stated laws ran.

## Does constant speed fit?

Use one speed and one common offset per screen. For predicted product $u$ compare a chord $\sqrt{2-2u}$ and a great-circle arc $\arccos u$. At any fixed slope the optimal maximum error is half the spread of residuals before adding the offset. Minimize over slopes at the crossings of those residual lines and zero. Include all first counts in a split class.

| Law | Chord errors at Levels 1, 2, 3 | Arc errors at Levels 1, 2, 3 |
|---|---|---|
| Pairs | 0.898, 1.638, 3.119 | 0.500, 0.582, 0.435 |
| Corners | 0.740, 1.481, 2.962 | 0.177, 0.354, 0.707 |

Neither model fits exactly. Within one delivery the arc survives throughout and the chord fails from Level 2. This tests the chosen direct ranges and common delay. The contact calculation already accounts for the counts on the surface. No inference of physical depth, time dilation or gravity follows.

```sh
python -B -m model.candidate_laws.hinge_pairs.front_trial
python -B -m model.candidate_laws.hinge_pairs.front_trial --last
```

Add `--control` to either command for Hinge Corners.
