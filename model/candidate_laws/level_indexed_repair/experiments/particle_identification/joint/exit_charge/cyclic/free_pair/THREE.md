# How do two neighbours tell which command came first?

**Buy three single grants at the same donor, clearing after each.** This guarantees a payment to the other observer within that command. The two can recover any finite sequence of these commands from their two books. Each direction of the shared contact suffices. For fixed equal block sizes on arbitrary initial doors, one and two grants can fail even with every worker's book.

This uses level-indexed repair v0.1 without a new service rule. The final law remains open. [Plan](THREE_PLAN.md) · [Native acquisition](three_acquire.py) · [Unsegmented books](three.json.xz) · [Decoder](three_read.py)

## 2a · Which readings are needed?

Take adjacent working registers Ada and Bea, one resident at every worker and no other funding. A is three grants at Ada and B three at Bea. Only one surplus travels at a time and the next grant waits for settlement. The readers know when the survey starts and ends, the block size and their common contact. They receive no intermediate cuts or command list.

At a worker each receipt is followed by an issue before anything else can happen there. Pair those two entries. Every unpaired issue starts a local grant, since only that worker then had a surplus. Take the first of every three unpaired issues as a local block start.

## 2b · Ordering every A against every B

At each A start, just before its first issue, Ada counts earlier payments to Bea. At each B start Bea counts earlier receipts from Ada. **The A came first exactly when Ada's number is strictly smaller than Bea's.**

If A came first, Ada made at least three issues in its block. Her three doors cycle, so at least one payment went to Bea. It was received before the B started. If B came first, every payment in Bea's count had already been issued when the A started. This proves both implications. Merge the two ordered lists of block starts by that comparison. Exchanging the roles gives a second decoder. The argument works with loops and repeated visits to a donor. It uses no global time.

## 1 · Minimum size and measured controls

On the complete Level 0 opening in the plan, the first two paths from 0 start through 5 and 3. Those from 11 start through 14 and 18. The two sets of working paths are disjoint between donors. AB and BA leave identical books, clock reports, retained pages and local funding positions with either one or two grants per command. At three, the contact in both directions distinguishes the two orders. This proves minimality for the stated guarantee over initial doors. Particular preparations can work with fewer grants.

On the [standard prefix](ORDER.md) of each complete sphere test all 3,432 words with seven As and seven Bs under both receipt priorities. The four series contain **13,728 native runs**. Both comparisons reconstruct every word. The forward comparison uses the counts on the Ada-to-Bea contact at the two stations. The reverse uses the opposite contact. They share the same two journals and count as one trial. These are exhaustive deterministic results for that menu.

Applying the [previously measured permutation table](../turns/THREE.md) to the decoded words reaches all 120 calculated answers. The proof here recovers the order. The table supplies the interpretation of a word. Whether matter responds through the same permutations is a [separate question](FIXED.md).

Run `python -IBS three_read.py` to decode the books. The decoder sees only the two local byte strings and the outgoing and incoming slots of their common contact. Only after decoding does the checker compare to the command list. Run `python -IB three_acquire.py` with NumPy and a C11 compiler to regenerate every trial. Archive SHA-256 is `a65fc58287f996b41087fecbaeb44e4a3740ef899b8e60b08b84ada52b3723d5`.
