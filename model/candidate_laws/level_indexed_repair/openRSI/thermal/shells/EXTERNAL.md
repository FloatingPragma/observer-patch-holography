# One grant at the same local reading changes the seventh answer

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** After six readings at 23, even the complete signed past of the last reading leaves the seventh open. Give 40 one extra unit at the same position on its own book. Under ordinary priority, 23 may next **receive from 40** or **pay 40**. The timing of that grant is an external input. A second comparison changes the readings at 23 while leaving the other seven signed books and both endpoint mark streams identical through clearance.

[Six readings and two more](NEXT_PAIR.md) · [Original incoming payments](INGRESS.md) · [New native trials](external.json.gz) · [Acquisition](acquire_external.py) · [Exact replay](external.py)

## What the laboratory varied

Use command one at first clearance, zero shift and route, thresholds 113 and 118. Give 21 and 38 the same amount together, either 40 each or 60 each. Reserve one more unit for 40 in every trial. Number signed postings after clearance from one, counting both receipts and issues. Write $u[i]$ for posting i at u. A positive number in a book names a payer, a negative number names a payee and zero denotes collection.

At 40, posting 11 receives from 23 and posting 12 pays a collector. The latter leaves 40 with its reserved holding and no surplus. Its next issue goes to 23. Admit the extra unit **after posting 12 and before posting 13**, at receipt count six. The laboratory can do this at five different boundaries of the [committed service](../../../SPEC.md). The table gives the corresponding lengths of 23's book and the next receipt at 23 from 40. Each return is given as a signed position R and, in parentheses, a receipt ordinal.

| Trial | Completed half-services | Postings at 23 when funded | Ordinary R (receipt) | Reversed R (receipt) |
|---|---:|---|---|---|
| Early | 25 or 26 | 33 or 34 | 36 (19) | 35 (18) |
| Middle | 27 or 28 | 35 or 36 | 39 (21) | 37 (19) |
| Late | 29 | 38 | 42 (22) | 41 (21) |

The adjacent controls at 24 and 30 place the grant after postings 11 and 13 at 40 respectively. Its book length never decreases, so these five cuts exhaust position 12. Cuts in the same row give identical signed books and marks. The step numbers specify how to repeat the intervention. They give no elapsed time. **40 cannot choose among the five cuts from its recorded history.** No entry, receipt or mark at 40 changes between them. Choosing a different cut needs information or timing beyond that history.

## The first disagreement

Compare Middle and Late. At each stop ask for the preceding and current signed entry at 23. Under ordinary priority the [first six pairs](NEXT_PAIR.md#what-23-records) at stops 33 through 38 agree with the original unpulsed trial. Match every payment to its receipt on the same directed link by ordinal and include all previous entries on each book. Even the resulting eight prefixes in the past of $23[38]$ coincide. At 40 that past ends at posting 8, before the extra grant.

| Stop at 23 | Middle | Late |
|---|---|---|
| 38 | 10, 38 | 10, 38 |
| 39 | 38, 40 | 38, −40 |
| 40 | 40, −40 | −40, −10 |

In Middle, $40[13]$ pays 23 before 40 receives again. Its payment is the last of three receipts at 23 in one intake. In Late, $40[13]$ receives from 23 and $40[14]$ pays 23. The past through $23[40]$ in Late agrees with the unpulsed one. Reversing priority moves the Middle versus Late disagreement to $23[37]$, where Middle receives from 40 and Late from 38. The full past still agrees through 36.

With ordinary priority, choose Middle or Late by a fair independent bit. A prediction based only on the common signed past through 38 succeeds at most half the time, even with private randomness. One extra bit selecting the timing suffices. This is a limit on the information in that prefix. In Middle the prefix ends **inside** an intake. Independent physical stops at each posting are an extra detector assumption.

The change finishes within a small number of entries. Middle and Late differ on the following signed positions only.

| Observer | Ordinary | Reversed |
|---|---|---|
| 23 | 39–43 | 37–43 |
| 38 | 67–71 | 66–70 |
| 40 | 13–14 | 13–14 |

At 19 the signed entries agree. Only receipts 8 and 9 change their raw carried marks, both from 128 in Middle to 129 in Late. Every raw mark at 40 agrees. Thus 19 can recognize Late on receipt 8 in this menu.

Compare Early with Middle instead. The **only** signed changes are at 23, positions 36–40 under ordinary priority and 35–40 under reversed priority. Even the two entire raw mark streams agree. All three trials have the same count of every signed entry type at each observer, including collector issues. Neither funding totals nor any additive cost per signed type determines the eight answers. One unit is the smallest nonzero integer grant. With zero, pausing and resuming at any of these cuts would leave the deterministic service unchanged.

## What time could 23 assign to the grant?

Use only the order on the signed books, the matching payments and the local admission between $40[12]$ and $40[13]$. Let $t_i$ be fixed strictly increasing dates on 23's own book. The **exact open interval** of compatible grant dates G in that comparison is

```math
t_{32}<G<t_R,\qquad 0<t_R-G<t_R-t_{32}.
```

Indeed $23[32]$ pays $40[11]$. No later posting at 23 reaches $40[12]$. The first successor at 23 of $40[13]$ is precisely the receipt R in the table. Insert the grant in the local order at 40. Any interior date distinct from the fixed dates respects all their comparisons. Order the dated events accordingly, extend to a topological order and interpolate the remaining events in the open gaps. A cycle would require an existing contrary comparison. A tie with an unrelated posting also works by merging those two events first. The same test using only 19's dates gives the interval from its signed posting 4 to 15, open at both ends, in all three trials.

If only receipt dates at 23 are fixed, replace the lower endpoint by its sixteenth receipt, posting 31. With no calibrated dates there is no positive minimum elapsed delay. If a separate controller must first hear a trigger at $23[k]$ with $32<k<R$, the additional order constraint replaces $t_{32}$ by $t_k$. This is a statement about order alone. For example, in the ordinary Middle acquisition a trigger at posting 38 would miss the grant, already made before that intake. A trigger at or after R is too late even using order alone. No such later trigger reaches 40 via the existing payments before the grant. A physical channel with a minimum delay would impose further constraints. The laboratory cuts alone do not provide one.

## A detector that includes the timing choice

The signed past alone cannot select the continuation across these interventions. This leaves room for an enlarged autonomous detector that includes the timing choice. Here is a sharp cost under a specific calibration. Use the [passive measurement conditions](NEXT_PAIR.md#the-prediction-from-the-first-six), including the control, memory and power supply in the instrument. Reproduce the eight stop answers from 33 to 40 on separately stopped copies. Assume equal posting gaps $\Delta>0$ in each preparation, in common units. Take the same generator, lower bound and detector for both priorities and all three timings.

Every word of eight pairs contains different answers at some pair of stops for **each** separation from one to seven. In reversed Early the answers at 33 and 39 coincide, but 34 and 40 distinguish that same separation. Certainty forces orthogonal supports at each distinguishing pair. Cancelling the common earlier evolution gives seven consecutive zero spectral moments. For mean excitation E above the common lower bound, the [finite clock theorem](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives

```math
E\Delta/(\pi\hbar)\ge 7/8 .
```

If all six preparations attain equality, **at least 48 dimensions and six independent ground vectors** are necessary. The sets of answers in the six words are pairwise different. Take any pair of preparations and choose a label present in one and absent in the other. At equality each pure component occupies eight equally weighted levels with spacing $2\pi\hbar/(8\Delta)$. Its eight sampled vectors span its full orbit. The vector with the exclusive label is orthogonal to the entire opposite span. That span is invariant under evolution in both directions, so the whole first orbit is orthogonal to it. This also works with different step lengths across preparations. In a mixed input each positive-weight eigenvector answers with certainty and must itself attain the mean bound. Every such orbit span contains a vector at the common lower energy. Thus a stationary projective measurement on the whole instrument can identify the six alternatives without disturbing any promised orbit.

Six independent eight-level blocks attain the dimension and energy bounds. In each block take the uniform superposition, evolve by the indicated spacing and label the eight orthogonal translates with the prescribed answers. The measurement is fixed across blocks. This realizes only the specified detector task. It puts the timing information in the preparation. A genuinely later free choice requires a new input.

## Extent and replay

The native comparison has 28 trials, two priorities, two amounts and seven intervention cuts. Both worker traversals give identical archives for the same priority. The replay compares every signed entry and both raw mark streams with the [integer rule](warning.py), checks the unpulsed controls and reconstructs the causal bounds. Run `python3 -IBS external.py` here. In the repository environment run `python -B acquire_external.py` for a native comparison.

The three timings and their differences extend to **any integer grants of at least 33 at 21 and 36 at 38**, even unequal. Through half-service 43 at those amounts each donor always pays three per visit. These are the peak net spends. Reducing either by one breaks that saturation test. Raising either can only increase the corresponding unspent balance through the cut. At 43 all five schedules agree in every balance, next door, current carried mark, book length and next service side. Each endpoint has ten receipts. Earlier entries remain different, but none selects a later payment. Thus the suffix agrees through clearance for any fixed such purchase. This is an induction on the integer rule, subject to storage limits on direct runs.

For [source coverage](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs), weigh the controller and the resource supplying the unit together with the instrument, or bound the external work they contribute. The records establish a change of the ordered answers at fixed grant counts. They give no conversion of the unit to energy and do not establish where the controller sits in a proposed geometry. No measured work or gravity follows from the timing intervention alone.
