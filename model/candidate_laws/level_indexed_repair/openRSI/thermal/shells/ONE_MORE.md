# A second reading at 36 round trips

**2a and 2b · OW-03 and OW-27.** At 6118 both single releases below give 72 payments along the path between the two named receipts. Every contact on each path is traversed equally often in both directions. Each is covered by the earlier [round-trip comparisons](FIVE_RINGS.md). Yet both answers at the last receipt differ.

| Release | First payer to 6118 | Credits at 6118 | Last sector | Does 6369 return before the following issue? |
|---|---:|---|---:|---|
| 5877 | 5877 | 70 to 75 | 0 | No |
| 6114 | 5873 | 70 to 71 | 2 | Yes |

Use the [closing issue procedure](SECOND_DIAL.md) on bounded Level 202, opening 1477, placement zero and stock one after joint clearance of 8192 at each of 732 and 2124. Give 6369 two additional units on its first new receipt. Use a fresh copy for each question. Ask for the sector on the untouched continuation, or give 6118 one unit at the named receipt and fund the first target other than 6369 with two on arrival. For the latter question both runs include a return from that helper and a following issue at 6118. All priorities and traversals give the displayed results.

[First forecast](ONE_MORE_PLAN.md) · [Additional stops](ALL_STOPS_PLAN.md) · [Acquisition](acquire_one_more.py) · [Fifth receipts](one_more.json.gz) · [Extended record](all_stops.json.gz) · [Exact check](one_more.py)

## Why a new stop matters

With no extra grant or one at 6369, the release by 6118 ends with a payment to collection after its fourth receipt. With two, that payment returns. On this previously absent fifth receipt 6118 answers no. On 5636 at the same credit 74 the answer is yes. At credit 73, both gave sector one and **no, no, yes** across the three preparations of 6369.

A count correction to the second plan matters for replication. Its four listed extensions add **seven** receipts altogether. The first new question was already tested, leaving six further questions. The plan miscounted these totals by one. The complete new list is receipts 5 to 7 on 6118, 6 on 5636, 6 and 7 on 5873 and 6 on 5877. All seven give a locally closed no. The reader checks every original path under all three relay settings. At the two-unit setting there are 96 stops including seven on 6118's own launch. At the other settings the original 89 suffice. The earlier 39- and 55-frequency results concern [that original panel](SECOND_DIAL.md).

## A clock calibrated by payments

If the equal round trips and directed durations carry through the private supplement, both paths in the table take 36 R. The extra issues to collection are off the path to 6118. The transfer assumption includes any cost of issuing them when forwarding. The first path uses the 6118 to 6369 round trip twice and the second never uses it. If the supplement changes a handling time the equal-date inference needs testing again.

Under this calibration any rule using only elapsed time from an identical first-receipt preparation fails at 36 R. It fails separately on the sector and on the return. For either question, even a stochastic rule on the date alone has worst-case error at least one half. A different arrival history or initial preparation is available to the observer.

Take the specific calibration of R/2 per through payment throughout. The reader finds just this one conflicting date among the 89 stops on ordinary launches with the two-unit setting. Retaining **who paid first** resolves it. For a single free clock whose preparation may depend only on this payer, a cycle of size 43 fits all releases, even the launch by 6118, with all three instruments. Use position 0 after 5873, position 31 after 5877 and advance one position per R. Read credit relative to the first sector and use one yes/no detector per instrument setting. There are no conflicting answers on a position for the same question. The payer is read before forecasting. The chosen position labels are fitted to the archive.

## Why 43 is sharp

Assume a common sampled unitary U, a fixed detector for each question and certainty on fresh copies. Pick one unit vector in the support of each first-payer preparation. Every certain answer holds on that support. For payer 5873 write $v_j=U^j x$ and $m_j=\langle x,v_j\rangle$, linear in the second slot.

The reader pairs dates giving different answers to the **same** question, using both the sector and the return observations. Thus $m_j=0$ for every j from 1 through 57 except possibly 19, 42 and 43. Put $t=m_{19}$. The Gram matrix on 0, 19, 38 and 57 is tridiagonal with off-diagonal t and its conjugate. The three-vector principal minor requires $|t|^2\le1/2$ and the determinant $1-3|t|^2+|t|^4$ excludes equality. The first 42 vectors therefore have a positive definite Gram matrix, split into blocks of at most three by index modulo 19.

In dimension 42 these vectors are a basis. The expansion of $v_{42}$ can use only blocks 0 and 4, from inner products at indices 0 and 23. That of $v_{57}$ can use only blocks 14, 15 and 0, from indices 14, 15 and 38. Their inner product vanishes since the lag is 15. The common block 0 has indices 0, 19, 38. Its inverse Gram entry from first to last is $t^2/(1-2|t|^2)$. Hence
$$
 0=\langle v_{42},v_{57}\rangle=\overline{m_{42}}t^3/(1-2|t|^2).
$$
If $m_{42}=0$ the squared projection norm of $v_{42}$ in the remaining pair 4, 23 is only $|t|^2/(1-|t|^2)<1$, impossible. Thus t vanishes. The first 42 vectors are orthonormal and $v_{42}$ is a scalar multiple of $v_0$. It follows that $U^{42}$ is scalar on the full space.

Across the two payers, date differences with incompatible readings cover **every residue modulo 42**. The second initial vector must then be orthogonal to all 42 basis vectors, impossible. This proves the minimum Hilbert dimension. The conclusion depends on the joint tests, the reset rule and the stated dates.

## A test requiring only the order of local receipts

Consider another question. How much memory suffices if the same operation advances it once per receipt? Give it one preparation at the first receipt on ordinary launches (A), another if 6118 launched (S), and no later input except the tick. Ask one question per copy. Use the same sector detector and one detector per relay setting across all stops. The model must encode the answers to the three alternative procedures. It need only give a reading when the stop exists. This is a conditional model of these observations. It does not tell the law when to generate a receipt.

The sector advances by one modulo three starting at 1 in both rows. For the binary readings the records reduce to this table. A dash marks an absent stop.

| Launch | Supplement at 6369 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---|---|---|---|---|---|---|
| A | 0 or 1 | Y | Y | N | N | N | – | – |
| A | 2 | Y | Y | N | Y | Y | N | N |
| S | 0 or 1 | Y | N | N | N | – | – | – |
| S | 2 | Y | N | Y | Y | N | N | N |

The entries on A combine launches. Where a question is available on more than one launch all the answers coincide. A future comparison across those launches relies on the common A preparation and the same update.

| Receipts included on A and S | Minimum with a fixed quantum channel | Minimum with a fixed unitary |
|---|---:|---:|
| 5 and 4 | 8 | 9 |
| 5 and 5 | 9 | 10 |
| 7 and 7 | 12 | 14 |

**Proof.** Give two stops the same number of additional receipt ticks and ask the same question where both answers exist. If they ever differ, the original two memories have orthogonal supports. The future test pulled back through the common channel is already a distinguishing measurement. With a unitary step, the same argument permits backward shifts. The [reader](one_more.py) checks every pair and every possible common shift.

With forward shifts only, the only pairs left are A4 with S4 on the first panel, S2 with S5 on the second and A6 with S6 and A7 with S7 on the third. Each list consists of disjoint pairs. Keeping one member per pair along with all singletons gives the stated lower bounds. Attain them by identifying each such pair. Whenever both merged stops have recorded successors, their successors also merge. Give each remaining position its own orthogonal basis vector and send it to its successor by a deterministic channel that reads and prepares the basis label. Complete unused transitions and answers arbitrarily. This is also a classical finite memory. With backward shifts no pairs remain. A permutation cycling the two rows separately attains the unitary bound.

This explains the forecast at the fifth receipt. In dimension eight on the first panel the other seven positions already need seven orthogonal directions, each orthogonal to both fourth stops. The fourth stops must coincide and hence give the same fifth answer under a common update. The observed difference rules that out.

**Finite errors.** For a family of N pairwise distinguished positions, error at most $e$ at each tested stop implies $\mathrm{tr}(\rho_i\rho_j)\le4e$ for each distinct pair. Split $\sqrt{\rho_i}\sqrt{\rho_j}$ using the distinguishing effect and its complement. Each term has Hilbert–Schmidt norm at most $\sqrt e$ by Cauchy–Schwarz. The squared trace of the sum of the N density matrices is at most the dimension times the trace of its square, giving dimension at least $N/(1+4(N-1)e)$. Thus error strictly below $1/[4(N-1)^2]$ preserves the integral bound. This is a tolerance for a proposed predictor, independent of how often the native procedure is repeated.

Run `python3 -IBS one_more.py` for the replay. Use `python3 -IB acquire_one_more.py` and `python3 -IB acquire_one_more.py --all` in the native environment for both acquisitions. Each compares both traversals at both priorities. The two archives store one traversal each. No part of the order-only proof needs an elapsed-time claim. It uses the registered local readings and the specified memory model. A payment history, including the private setting at 6369, still gives a direct prediction. Neither the dimension bounds nor the encounter at 36 R establish a free physical clock or gravitational time dilation.
