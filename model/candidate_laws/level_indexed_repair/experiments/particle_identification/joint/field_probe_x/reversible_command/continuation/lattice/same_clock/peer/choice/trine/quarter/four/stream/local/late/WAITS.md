# The same grant entry can give four answers

**2a and 2b · Observer 0 · bounded Level 202 · seed 1478.** The [joint question](pair/README.md) costs three units when the laboratory responds immediately. Its funding log alone cannot certify that timing. **Four units together are necessary and sufficient in the worst case** if even two silent half-visits are allowed between a trigger and its grant. The bound concerns the minimum total budget. Several grants can also use four or more units.

[Collider comparison](https://ldc.floatingpragma.ai/?view=openwave&experiment=two-bits-local) · [Local records](silent.json.gz) · [Reader](waits.py) · [Native reconstruction](silent.py)

## A question 0 can read without timing the laboratory

Use [A and the four late pairs](pair/README.md#what-0-can-do). Give 0 four units at once on the cleared opening. Count outward payments and receipts together from the first new entry. **X is 1 for a receipt at entry four. Y is 1 for an outward payment at seven.** Equivalently, Y says that at least two payments have arrived by six.

| Late sites | Entry 4 | Entry 7 | XY |
|---|---|---|---|
| 19 and 19 | Pay | Receive | 00 |
| 19 and 29 | Pay | Pay | 01 |
| 19 and 23 | Receive | Receive | 10 |
| 23 and 14 | Receive | Pay | 11 |

All four records have twelve entries with identical totals on every channel. The readout uses only 0's signed entries. Both receipt priorities and both traversals agree. This preserves the [dimension bound](pair/README.md#a-dimension-bound-for-any-proposed-quantum-calibration) for a fixed detector with no other preparation information. Four classical labels still suffice.

## What went wrong at three

The laboratory gives one unit initially, then one after entry one and one after entry four. The [service](../../../../../../../../../../../../../../../../service.c) can process other payments without writing anything at 0. A half-visit here is a step of the replay used to test the guarantee. No observer clock measures it.

| Silent half-visits after entry 1 | After entry 4 | Answer read at 2 and 5, always on 19 and 19 |
|---:|---:|---|
| 0 | 0 | 00 |
| 0 | 2 | 01 |
| 2 | 0 | 10 |
| 2 | 4 | 11 |

Each row matches the corresponding immediate trial on the indicated preparation label in **every** signed entry, mark from 5, direct register and local service ending. The observed grant entries are identical too. With at most one silent half-visit per split the original question survives every attainable wait on all four preparations. With two, the first bit can already fail. The last line illustrates a longer wait.

## Why feedback cannot recover the missing bit

Use positive whole grants at 0. Each grant after the first requires a new local entry and a completed service. The controller has 0's entries, receipt marks, registers and past funding decisions. A setting gives the entry and amount. The laboratory may delay admission while the entry stays unchanged. Neither clearance nor the time spent waiting is signalled.

Compare **00 and 10**. Write $n$ for the initial grant and $j$ for the entry chosen for a second grant. Use these two allowed histories.

* On 00 wait two silent half-visits if $j=n$.
* On 10 wait two if $n=2$ and $j=4$.
* In every other case and for every third grant, act immediately.

The native replay starts with every affordable first grant and branches at every attainable subsequent service ending, for every affordable amount. The **30 funding logs** on each side have identical responses in pairs. The reader checks that the branches exhaust the next stops in the recorded replies and preserve the earlier prefixes. In particular the chosen wait never depends on a later decision. By induction, feedback sees the same information whenever it must decide. Even a randomized policy with the same random choices on both histories cannot guarantee success. Four at once avoids every split.

## A late choice that survives the same challenge

On [B and C](again/README.md) use the [earlier cut at entry two](../../../../../../../../../../../../../../../../openRSI/community/late/README.md) instead of entry six. Give two units at 0 and one after entry two. Compare the detour delayed by two silent half-visits with the direct path funded immediately. Their entire local records still agree at seven. Give three more units then. **Entry twelve is a receipt on the detour and an issue on the direct path.** Thus 0 can recover the choice in a continuing history. The detour is B/8 or C/10.

We predicted the direction from the earlier entry-six trial. It survives all attainable waits on both splits through clearance. For the first split these range from zero to two on the detour and only zero on the direct path. At seven they range from zero through 8, 4, 6 and 10 respectively on B/8, B/10, C/8 and C/10. These are controls of the payment order. They assign neither a physical duration to silence nor a relative quantum phase.

Run `python3 -IBS waits.py` here to check the saved records. With NumPy and the native build tools, `python3 -IB silent.py` regenerates them from the original openings and compares both service traversals.
