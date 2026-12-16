# How early can a single charge comparison detect neutral exchange?

**After 12 continuing writes, holders 3 and 5 together can detect nonzero neutral exchange from a single terminal question on repeated releases. After 14, holder 3 can do it alone. After 18, the two ends give a tighter bound.** No neutral letters, earlier charge records or launch phases enter the estimator. There is no claim about a single trial.

[Calculation](first_charge.py) · [Readings](first_charge.json) · [Earliest stops](test_first_charge.py) · [Later bounds](test_path_precision.py) · [Neutral comparison](../row_23/three_write_profile.md)

## 2a · Which readings enter?

Use the [seven named holders of 1235](path_volume.md), Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Repeat any preparation on the six neutral holders with three upper labels. On separate copies measure the original [conserved exchange Q](../row_23/neutral_balance.md) before B. On the test copies add one visitor at X, keep the balanced exterior fixed, start with zero active fields and use the registered three-write schedule. Count waits. Each stop below ends a fresh trial with no earlier question. These are simulated follow-ups.

Let p be the probability of the answer yes. The coherent uniform sum of the 20 neutral words gives the reference c. For every mixed or coherent preparation on this domain,

    L Q ≤ p − c ≤ H Q.

| Write | Question | c, rounded | L | H |
|---:|---|---:|---:|---:|
| 12 | Is the visitor at 3 or 5? | .042375405 | .00098 | .096 |
| 14 | Is it at 3? | .032926206 | .0028 | .098 |
| 18 | Do both ends 1 and 6 report it absent? | .386409805 | .018 | .178 |

The intervals on c are in the tests. If the observed excess is d with total absolute uncertainty e including reference and calibration, use max(0,(d−e)/H) ≤ Q ≤ (d+e)/L. Reject the calibration if d+e is negative. Finite precision cannot distinguish zero from every arbitrarily small positive value.

**Example.** The incoherent uniform mixture gives .664362 at 18, so the comparison alone bounds Q between 1.561 and 15.443 in guide units. The independent neutral reading is 4.8. The two [complement extremes](path_volume.md) also have Q=4.8, yet give .665806 and .662917. This is a bound on the launch reading. Of these single terminal tests, none reconstructs the full profile. Repeated interventions on a single copy are a different instrument.

## 1 · Finite implication and minimality

Q is a positive sum of ordered odd projectors. At zero the 12, 23, 45 and 56 pairs are symmetric. The turned 34 term then forces symmetry there too. Adjacent transpositions generate all permutations, leaving precisely the uniform sum at this occupation.

Let M be the yes effect pulled back through all the unobserved visits. Each route of the visitor acts on the remaining words by a linear combination of permutations with coefficients independent of their names. This holds because vacancies and upper letters have equal electric charge and on this tree the visitor position fixes the flux. Both the route operator and its adjoint preserve the line of the uniform sum. Thus M−cI and Q vanish on the same line. In the basis eᵢ−e₁₉ of its orthogonal complement the tests enclose all 19 leading principal minors of M−cI−LQ and HQ−M+cI strictly above zero. This proves the bounds including the off-diagonal terms for arbitrary preparations. The tests propagate interval enclosures from the integer fluxes at 180 or 224 bits.

The minimum concerns a fixed binary subset of the seven positions at **one** terminal count. Either polarity is allowed. It excludes earlier questions, changed visitor paths and other launch apparatus.

* Through write 6 an input of Q=12/5 gives all the same position probabilities as the coherent reference. Apply a sign set by letter 6 to the uniform sum and undo the first two spectator turns in reverse order, first 56 then 45. After two writes only the sign at 6 differs. The first transfer to 6 at write 5 comes solely from 5, giving the same probability for either preparation. Neither endpoint of that transfer moves at 6. Holder 6 still agrees at 7. The influence cannot reach 2 until the succession 65,54,43,32 at 5,7,9,11.
* For the other early subsets the [interval test](test_first_charge.py) finds a vector with strictly negative centred reading. A numerical eigenvector only proposes the signed integer coefficients. Interval evaluation checks the sign. The first positive orientation is uniquely {3,5} at 12. The singleton search includes complements through 13.

## 2b · Relation to the five positions

Even at 57 a weighted average in order 1 through 6 then X, using (195,0,23,15,16,55,4), gives the weaker interval .038 Q to 42.64 Q above a reference of 14.315988247831. These weights were selected by inspecting the response operators. Hence exact equality with this reference distinguishes the zero boundary. The [five-position theorem](path_memory.md) excludes an exact continuous determination of the full value on unrestricted inputs. These statements are compatible. The detector gives no conversion from Q to physical energy, proper area or gravitational coupling.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.first_charge` from RER.
