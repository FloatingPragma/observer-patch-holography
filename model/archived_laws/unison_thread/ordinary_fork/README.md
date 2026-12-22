# Two ways round a corner on one ordinary L2 opening

**1 · 2a · 2b.** On Thread opening 1652001 the same vacancy can get to the same home on the same active write with different signed gains around one corner. All homes agree on their closing loads across the two preparations. **Only the second comparison preserves the initial link calibration.** Both comparisons share the original random draws. They give no independent trials of the detector noise.

[Plan](PLAN.md) · [One follow-up](NEXT_PLAN.md) · [Original manifest](ordinary.json) · [First alternative](alt.json) · [Second alternative](next.json) · [Delivered receipts](audit.json)

| Intervention | Ordinary vacancy route | Alternative | Reversed offers | Detector | Seal at detector, original / alternative |
|---|---|---|---|---:|---:|
| [Write 1, corner 112](choice.json) | 78 → 66 → 67 → 65 | 78 → 79 → 76 → 65 | 78–79 | 1 | 147 / 193 |
| [Write 2, corner 3](choice_next.json) | 224 → 160 | 224 → 208 → 192 → 176 → 160 | 160–224, 176–192 | 163 | 148 / 102 |

The three complete runs took 125, 171 and 79 active writes respectively. Each had 47 strict repairs. Write numbers refer to each home's ordered active reports. The seal is the local receipt clock. A chain of several contacts on one write supplies an order but no independent elapsed travel time.

## What differs

On write 1 an exchanged offer pair changes the initial pulse on its edge. It also changes the initialized link there. This fails the shared calibration requirement, even though only a six-edge circulation differs in the gains. The [follow-up](NEXT_PLAN.md) retained the original and fixed the first eligible write after initialization. There every opening pair at 1 agrees exactly, as do all words and gains on 1. The two exchanges at 2 still change local pulses. The only gain difference on 2 is a five-edge circulation. In both comparisons the remaining gains agree through 4. New differences appear on 5. A reader conditioning on the same subsequent gains can use reports determined by the input through 4. It must stop before using a changed update on 5.

The detector is the lowest-index adjacent home outside the ring. On 1, home 1 records 68, 40, 40 in both preparations. On 2, home 163 records 30, 30, 40 versus 30, 40, 40. Its second contact with 160 reveals the route despite **zero gain difference** at 163. A test of field sensitivity alone must hide these words and other route information. The preparations here give no verdict from absolute field readings.

## How the choice and comparison work

The [selector](choose.py) reads the ordered contacts and load words after delivery. For each write, then corner, try each orientation and starting home. Keep the lexicographically first directed trajectory whose nonzero gains exhaust the transfers on that ring. Require the complementary arc to be traversable in the actual appointment order. In particular, a receiving slot comes before the outgoing slot at each intermediate home. For these selections each transfer has sender and receiver words 12 and 28. Any intervening slot on the carried vacancy records 10. Other traffic can use a ring home before or after the trajectory. For instance 65 sends a vacancy to 50 before receiving the selected vacancy on 1.

For a discrepancy $q=\pm1$ the sending home gains $-q$. Orient the ring along the original route. Adding $q$ to the gain at each departure and $-q$ at the other end deletes that route and adds the complementary trajectory. The signed sum at every home vanishes. The [audit](audit.py) verifies exactly these differences on the full set of edges from both delivered endpoints. It also checks the opening and closing loads and the ordered visit lists through the intervention.

The known gain at each slot and the opening load fix all entering and leaving loads by addition. Require each proposed split to be balanced, with admissible loads, including off-ring contacts. At an odd-total contact the larger outgoing load forces the winning endpoint. At an even total neither direction matters. Only after the route is fixed does the reader inspect the opening order and request exactly those exchanges where the forced winner differs. Fewer exchanges cannot realize these same gains in these slots. The actual [reruns](run.py) start from initialization with those designated reversals. No word or gain is patched in the settlements.

The archive checks cover the pinned Collider, second legal service, file hashes, version audit, receivers 0 and 319, and the selected detector. At the intervention the audit checks raw opening pairs by equality under the recorded swaps. No loop values or opening means are scored. In [audit.json](audit.json), each receipt row gives home, partner list, ordinary words and alternate words. Each changed row gives lower home, higher home and the alternative minus ordinary gain of the lower home.

## Replay

From the repository root with the [one-write prerequisites](../one_write/REPLAY.md), check an existing archive directory tree with the following commands.

```sh
p=model.candidate_laws.unison_thread.ordinary_fork
d=model/candidate_laws/unison_thread/ordinary_fork
root=../runs/thread-ordinary-fork-165
python -m "$p.choose" "$root" | cmp - "$d/choice.json"
python -m "$p.choose" "$root" next | cmp - "$d/choice_next.json"
python -m "$p.audit" "$root" | cmp - "$d/audit.json"
python -m pytest -q "$d"
```

For an independent regeneration, use a fresh prefix and the original numerical environment. The frozen choices and manifests stay in the checkout.

```sh
root=../runs/thread-ordinary-fork-replay
repo=../large-defect-collider
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m "$p.run" ordinary "$repo" "$root"
python -m "$p.choose" "$root" | cmp - "$d/choice.json"
python -m "$p.run" alt "$repo" "$root-alt"
python -m "$p.choose" "$root" next | cmp - "$d/choice_next.json"
python -m "$p.run" next "$repo" "$root-next"
python -m "$p.audit" "$root" | cmp - "$d/audit.json"
```
