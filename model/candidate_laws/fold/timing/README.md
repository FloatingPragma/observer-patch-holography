# Can observers read how many comparisons advanced a register?

[Fold](../README.md) · [Plan](PLAN.md) · [Calibration](PULSE.md) · [Memory proof](MEMORY.md) · [Counts](counts.jsonl)

**2a · Observer measurements.** Yes, for a prepared pair of registers on Fold. With exactly 26 questions in every release, one register identifies all five counts in the grouped records on each sphere. The second agrees within the declared uncertainty. **2b · Shared history.** All homes can compare the same report. Neither instrument runs independently during a wait. Proper time, spatial propagation, a gravitational response and the final law remain open.

Three measurements answer different questions.

* [One pulse](PULSE.md) bounds an actuator setting. Another setting gives byte-identical journals until the authors issue a half-strength probe.
* [A comparison whose result is set aside](MEMORY.md) must preserve certain products for a phase to survive. A sufficient calibration replaces the least-disturbance assumption in the conditional memory theorem.
* [Two registers](panels.py) count advances triggered by actual answers. The turn angles are supplied by the detector. No oscillation frequency is fitted.

## How to advance a register with comparisons

At the marked seam (6,0), homes 2 and 3 on 20 homes, or 10 and 13 on 80, prepare two X tips and one Z helper. Every step uses the existing [public service](../play.py). Each of four opportunities has the following six comparisons.

1. For the first tip ask its Z parity with X on the helper. Sign $+1$ triggers both advances. Sign $-1$ skips both.
2. With parity sign $s$, ask the helper along $(0,s\sin\theta,\cos\theta)$. Record $t$.
3. Read the helper along Z and keep that sign for the next use.
4. Repeat these three steps with the second tip. Use its own parity sign in its direction and the first trigger to choose whether to turn.

A skip sets $\theta=0$. Otherwise the two cosine and sine pairs are $(3,4)/5$ and $(-5,12)/13$. Finish by reading both tips along X, or both along Y. Multiply each terminal sign by the product of $ht$ over that tip's four uses. Here $h$ is the previous helper Z sign at the start of each use, initially positive. Neither the parity signs nor any count enter this correction.

**Why it works.** In Fold's [matrix representation](../QUANTUM.md#sharp-answers-and-memory), starting at the positive helper pole the parity branch leaves amplitudes proportional to $I|0\rangle+s Z|1\rangle$ on the helper. Write $c=\cos(\theta/2),d=\sin(\theta/2)$. Contracting with either tilted answer gives $cI-idZ$ or $iZ(cI-idZ)$ up to phase. Starting at the negative pole swaps the helper components, which adds a factor $sZ$. Thus the action is a turn by $\theta$ with a Z correction exactly when $ht=-1$. The helper then factors. Its reset cannot change the data. The parity and tilt answers are each conditionally fair. This derivation also holds for input amplitudes with spectators. An [exact rational test](test_memory.py) checks the maps on a spanning set and every possible answer.

At $k$ triggers the corrected X and Y means are the real and imaginary parts of $(\cos\theta+i\sin\theta)^k$ for each register's active angle. The phases have no joint integer relation modulo a whole turn. Indeed the bases are $(2+i)/(2-i)$ and $(2+3i)/(2-3i)$. In the Gaussian integers the two numerator primes and their conjugates are distinct up to units, with norms five and thirteen. Unique factorization forces both exponents of a relation to vanish. This statement concerns exact means. It gives no unlimited resolution at finite sample size.

## What the first reader predicted

In each sphere 3,072 releases supplied the data. The recorder stratifies by the true trigger count. It gives the [first reader](score.py) only two pairs of terminal frequencies in each group. The reader scores the five candidates by exact binomial likelihood with the common combinatorial factors removed. It retains all within a factor of 40,000 of the winner. For any one alternative the expected likelihood ratio against the true count is at most one conditional on the trigger assignments. A union bound over four rivals in each of ten groups gives a loss probability at most 0.001 under independent ideal draws.

The second register is reserved for comparison. Its positive fractions have simultaneous Hoeffding radii $\sqrt{\log(4000)/(2n)}$ for the twenty axis and group cells, with error probability at most 0.01. Every first-register prediction passed. The second alone leaves the following ties.

| Actual triggers | First retained, both sizes | Second retained, both sizes | 20 homes, second X positives | 80 homes, second X positives |
|---:|---|---|---:|---:|
| 0 | 0 | 0 or 3 | 100/100 | 92/92 |
| 1 | 1 | 1 | 91/357 | 118/402 |
| 2 | 2 | 2 | 95/582 | 72/563 |
| 3 | 3 | 3 | 399/417 | 365/379 |
| 4 | 4 | 1 or 4 | 33/80 | 47/100 |

Within each sphere the intervals exclude a common response across groups on both axes. An instrument that only counts booked questions misses the difference. A controller retaining the trigger count and preparing the corresponding final signs remains an alternative. The grouping uses the trigger record, so this is a blind reading of each ensemble, with no claim to recover the count from one final sign. The controller, helper and first trigger are shared. Agreement at home 8 or 33 is agreement on delivered copies.

## Replay

Run in the model environment with assertions enabled.

~~~sh
python -m model.candidate_laws.fold.run
python -m model.candidate_laws.fold.timing.panels --workers 4
python -m model.candidate_laws.fold.timing.score
python -m pytest -q model/candidate_laws/fold/timing
~~~

The [plan](PLAN.md) gives the seed ranges. Service runs forward on 20 homes and in reverse on 80. The tests also compare matched service orders on fresh seeds. These are native Python Fold releases. No collider data or records from other laws enter the experiment. The [receipt](counts.jsonl) stores counts and SHA-256 digests. Each release hashes the ordinary packed bytes including questions and all deliveries. Hash the ordered binary digests in each batch, then the batch digests in order. The first panel counts type, repeats, success flag and multiplicity. The second counts trigger number, terminal axis (0 for X), corrected signs and multiplicity. The replay regenerates and checks both.
