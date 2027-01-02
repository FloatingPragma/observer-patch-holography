# Three grants and a later one predict who can pay next

**2a · OW-04 · Whole Level 0, placement 1, seed 5007.** Worker 0 starts at door 1 with an empty account. Give it three units. Workers 11 and 5 each receive a payment. Repeat with a further unit after clearance. Worker 3 now receives a payment too. From measurements like these, observers can predict **1,879 payments on all 38 earlier solitary journeys** without assuming that anyone keeps a last unit.

[Replay in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=batch-test) · [Plan](PLAN.md) · [Ordinary and changed service](books.json.gz) · [Door control](hand.json.gz) · [Check](read.py) · [Lean proof](Batches.lean)

## What the observers measure

Use the contacts and source labels of the [earlier opening](../README.md). In a separate laboratory preparation set every balance to zero. Give grants to just one worker. Allow ordinary service everywhere, to clearance between batches. Compare the sender's issues and the recipients' signed entries. The inference uses only totals, with the split between batches hidden. Each observer uses its own receipt count and local order.

| Grants from empty | Funded worker's issues | Other issues |
|---|---:|---:|
| 4 | 3 | 0 |
| 2 then 2 | 3 | 0 |
| 3 | 2 | 0 |
| 3 then 1 | 3 | 0 |

All 38 workers and all three starting doors give this table under both receipt priorities. The two traversal orders agree. On the reference service, the three rows spending three yield identical signed contact books after removing grant announcements.

## What follows

Allow a different deterministic count at each worker, depending on balance and ready door. It may spend its last unit. Grants change only the balance. Each issue advances the door and spends one available unit. Clearance ends with no further issue possible at the unchanged input. The [reference service](../../../service.c#L77-L120) satisfies these premises.

1. Three grants give two issues. The worker ends with one unit and the door two positions ahead. At that balance and door the worker is quiet.
2. The first part of three then one must give the same total. The worker has no incoming payments or advance knowledge of the later grant. The last grant brings its balance to two. The total rose by one. If the worker did nothing its input would stay unchanged. If it paid twice it would exceed the measured total.
3. Varying the starting door tests all three possible next doors. This forces **silence at one and one issue at two** for every worker and door. The [all_hands theorem](Batches.lean) proves the implication. Of 13,824 affordable three-door tables through balance three, eight survive. They differ only at three.

If the count ignores the door, four together and two then two give another test. The first bill leaves one unit at clearance. Paying both at balance two would empty the worker on each split batch, giving four issues. Each worker in the original settlement does issue after a receipt brings its balance to two, ruling out permanent silence there. The [balance_only theorem](Batches.lean) strengthens the [earlier implication](../Single.lean#L142) by using just the total from four. The three-grant proof needs neither this activity witness nor independence from the door.

## What could fool a shorter test?

Change only the issue count on a temporary copy of the native service. Each book has room for 128 entries independently of the predicted count.

* **Pay both at two.** Four together still gives three. Both split trials now give four in every one of the 228 worker, door and priority combinations.
* **Pay both at two only when door 0 is ready.** This follow-up control reproduces every signed book for four, two then two and three. Starting on door 0, it can pay twice in the first batch of two and once in the next. Three then one exposes it in **76** cases, exactly the starts at door 1. Worker 0 pays 11 twice. Other workers can reply in both controls. The fourth issue always precedes any reply to the funded worker.

## From the empty preparation to a free journey

Compare the recipient sets for three and three then one. The extra worker identifies the destination of the third door. If no working receiver appears for the extra issue, it goes to collection. This reconstructs 108 working contacts and six exits before reading any solitary journey.

In the ordinary settled preparation each worker's opening book gives its next door and a balance of one. Give a worker one extra unit. Only that worker can pay. Its payment restores its balance to one. The single ticket is outstanding until its recipient alone can pay, or collection ends the journey. Apply [measured_step](../Single.lean#L160) repeatedly. The reader predicts every route before revealing the [archived continuations](../../charge/coverage/signed_exits/arrival/books.json.gz). All match from the shortest 13 payments to the longest 81. The [separate probes](../README.md) test what the holder can buy.

This is a retrospective prediction from new measurements. Transfer requires the same local policy across preparations. A worker remembering earlier grants could behave differently. The [plural trials](../../quiet_doors/SIGNED.md) test a class of responses with memory on the ordinary cleared opening. This evidence strengthens the local persistence result. It supplies no minimum lifetime, particle identity or historical reason for the service choice. The [revised reproduction proposal](../../../../../../openwave/4/level_indexed_repair/REVIEW.md) includes these controls. Its design passed independent review. Filing and award remain on hold.

Run `python3 -IBS read.py` here. With the law's native dependencies run `python3 -IB acquire.py` for the [byte comparison](acquire.py). From the repository's Lean directory run `lean ../model/candidate_laws/level_indexed_repair/openwave/free_persistence/batches/Batches.lean`.
