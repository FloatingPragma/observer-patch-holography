# OW-04 · What can the next recipient pay?

$$
s_i=4+g_i+C_i-D_i,\qquad h_i=(h_i^0+D_i)\bmod 3,
\qquad n_i=\min(3,\max(0,s_i-1)).
$$

$g_i$ counts added units. $C_i,D_i$ count received and issued tickets in worker $i$'s own book. $C_i$ is its clock. A visit issues $n_i$ units in hand order. Each working issue has a reciprocal receipt, and the absorbing boundary has no receiver. Let $J_i$ be the total issues when asking for one job, then adding a grant and asking again on a stopped copy. Test $J_i-1$ as the extra job. The prediction at every completed transfer before absorption is

$$
s=\mathbf{1}+e_p,\quad J_i-1=[i=p].
$$

At absorption $s=\mathbf{1}$ and all $J_i=1$. Within a transfer the unique pending ticket carries the response between stations. This is a discrete rule on contacts, with no assumed physical length, action or time interval per visit.

| Quantity | Implementation and check at f4ef9ef1ab |
| --- | --- |
| $n_i,h_i$ and receipt | [advance, service.c:79](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/service.c#L79-L116) and [settle, headline.py:60](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L60-L91) |
| $g_i,C_i,D_i$ and ticket identity | [journal, engine.py:292](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/engine.py#L292-L357) and [match, headline.py:93](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L93-L132) |
| Local trials $J_i$ | [mounted, service.c:123](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/service.c#L123-L153), [panel, acquire.py:30](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/charge/coverage/signed_exits/acquire.py#L30-L47) and [probe, headline.py:152](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L152-L175) |
| Contacts used to predict the path | [local, headline.py:28](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L28-L58) and [table and forecast, headline.py:177](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L177-L207) |
| Path actually read | [positions, headline.py:134](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L134-L150) and [audit, headline.py:247](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py#L247) |

## Finite argument

A worker that starts with a resident keeps one. At clearance it has no more than one. The one added grant can be spent once. An ordinary working receipt gives its recipient precisely that ability. Every issue is linked to the next by the receiver's own book. Splitting gives two issued tickets ahead of the next receipt, which the reader rejects. Infinite payments on a finite graph would feed a collector infinitely many times because the hands cycle and every worker has a path to collection. Finite funding rules that out.

The [Lean derivation](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean#L74-L136) proves saturation, single service, induction over all finite prefixes and a two-pay counterexample. [The local version](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean#L160-L180) needs a quiet one and the count observed at two. The [prior chain theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/Lean/ObserverPatchHolography/PayRule/Extra.lean#L185-L225) supplies the atomic context. The translation from C visits to stock steps, the notebook pairing, the probe operations and those empirical premises are checked separately. The proof does not verify C source.

## Reproduction targets and historical observations

All numbers are exact on these inputs. The gates are for a future reproduction. They were set after observing the archive. A pass would establish agreement on the fixed inputs.

| Gate | Previously observed |
| --- | --- |
| Each door measured before launch | 598 single issues between two receipts, 114 of 114 doors |
| Every payment predicted | 38 of 38 starts, 1,841 working contacts, 38 issues to collection, zero residual entries |
| One transferable job | 101 live and two terminal panels on releases 0 and 1. All 3,914 copy records agree. |
| Distinguish breakup and absorption | Spending both splits 34 starts between workers and four between a worker and collection. Seven of 20 ordinary prefixes give immediate absorption at 37. |

Inspect [the service](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/service.c), [the proof](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/Single.lean), [the receipt](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/RECEIPT.json) and [the replay](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/headline.py). [Reproduction commands](https://github.com/FloatingPragma/observer-patch-holography/blob/f4ef9ef1ab62459e72512c3aae33247c9ddab0c3/model/candidate_laws/level_indexed_repair/openwave/free_persistence/README.md#reproduce) · [Matched payments](https://ldc.floatingpragma.ai/?view=openwave&experiment=free-persistence)

**Scope**: One spendable excitation on a fully occupied, settled opening, observed until collection. Finite enumeration on a single seed, independent of hand settings for the structural result. No species, intrinsic lifetime, binding energy, spatial metric or coherent evolution is inferred.
