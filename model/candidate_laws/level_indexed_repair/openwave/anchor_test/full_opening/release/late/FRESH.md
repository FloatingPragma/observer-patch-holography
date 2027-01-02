# Can a new payment replace the memory at 22?

**2a and 2b · Whole Level 0 opening 5007 · [the registration and decision at 22](DUAL.md).** To make worker 35 (W) repeat its early answer, the shortest sufficient window ending at the decision contains **133 consecutive journal entries** at worker 22. Any shorter window fails. Even an adaptive sequence of new grants cannot recover the missing bit from new deliveries alone. One direction bit saved earlier suffices with the recent clock comparison.

This concerns all 24 pairs of the [native test](fresh.py), with the same decision trigger, peer clock, request and choice of release size within each pair. The full records still differ. A controller allowed to consult earlier history has other options.

## Which reading must be retained?

Compare the two pulse times after W's receipt 39 or 40, shifted by $6k$ as in the experiment. Fix priority, k, the two donor settings and the request to repeat or invert. Use 22's last receipt in the intake containing W's payment $31+2k$ to 22. Count backwards, with that receipt numbered one.

* **Sixth and last entries.** Both are receipts. The increase in worker 11's delivered credit between them is $3+a$. Hence 22 knows the donor bit a from this short window alone.
* **Last 132 entries.** Every field matches within each pair, including foreign marks, contact ordinals and clock readings. W's first answer X differs. Since the later answer is $Y=a\mathbin{\oplus}c$, the two required choices c are opposite. A rule on this window fails at least once per pair. On equal mixtures any randomized rule with independent coins succeeds exactly half the time.
* **133rd entry from the end.** This is entry $134+18k$ forward from release. It is a receipt exactly when $X=1$. Read that one bit and the previous clock comparison. The choice $c=X\mathbin{\oplus}a\mathbin{\oplus}i$ realizes request i, zero for repeat and one for invert. This reproduces the [live controller](dual.py) that reads the earlier direction at entry $118+18k$ instead.

Thus the window length refers to a recorder retaining a contiguous suffix and no other early information. A recorder that can mark a particular earlier contact can keep one binary answer. A fixed choice of which contact to mark or when to ask is part of the apparatus.

## Why future deliveries cannot separate the pair

Start both continuations after the indicated intake, before the optional grant. Allow the same legal new grants at any workers, ordinary resumable service and every newly delivered journal entry at all 38 workers. A laboratory can choose the next action based on all those new records. Exclude queries of older entries, copies of the older grant log, independent timing information, and controllers or external inputs carrying the old answer. In particular a new communication whose **content** is read out of an old journal falls outside this comparison.

The proof checks what can affect a new record in [ordinary service](../../../../../service.c), [funding](../../../../../continuation.py) and [journal expansion](../../../../../engine.py).

1. At the cut the two runs have identical wiring and priority. The [checker](fresh.py) compares the available balances, next doors, payment and receipt counts, next lane and quiet count, labels, carried pages, offers, acknowledgements and all current clock reports. It checks every native array other than the two archives of earlier contacts and earlier delivered marks. It also checks incoming and outgoing ordinals at each port, and that no old admission remains to be attached to the next entry. These are implementation checks for the implication. The observer test concerns new journal entries.
2. An identical new grant changes the same balances and attaches the same funding notice. Resizing storage copies older entries without consulting their values for service. With the premises above, the same next paying visit issues the same ordered payments. Each receiving worker then gets the same ordered contacts, labels and current marks. The same maxima, counters, clocks, confirmations and next doors result. Old tape entries and archived foreign marks are never queried to choose these operations.
3. In expanding a new journal entry, contact keys use the running directed counts. Earlier labels enter by their accumulated union. Prior grant notices have already appeared. Acknowledgement and first-gateway fields follow the same current reports. Thus both new entries and the premises for the next visit agree. Induction gives equality for every finite continuation under these inputs, including policies branching on new records. For randomized policies couple the same independent draws.

As direct checks, branch from each of the 24 matched decisions with either zero or one extra unit at 22 and no other grants. All 38 workers' new journals agree through clearance within every comparison. The singleton answer at W changes between the two grant settings. **The lost distinction concerns the required choice, even though the choice itself still works.**

Run **python3 -IB fresh.py** here with the native dependencies. The timing of the earlier pulse differs between histories. No claim of equal elapsed physical time, intrinsic randomness or spontaneous memory erasure follows.
