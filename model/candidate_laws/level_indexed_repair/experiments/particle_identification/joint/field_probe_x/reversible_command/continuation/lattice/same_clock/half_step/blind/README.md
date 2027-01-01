# Can ten observers lose the distinction between two paths?

**2a and 2b · Driven level-indexed repair v0.1 · Two bounded Level 202 collars.** Yes. Two programs give different answers to a paid question halfway through. Leave the question out and all ten signed books can be identical. Move just one grant and only Z can tell which path was taken. All three experiments give the same final answer at N.

The [local trigger experiment](local/README.md) lets N, P and Z use their own receipts to decide when to ask.

[Replay the path comparison](https://ldc.floatingpragma.ai/?view=openwave&experiment=middle-inquiry)

[Native records](books.json.gz) · [Reader and ledger audit](read.py) · [Acquisition](acquire.py) · [Finite check](strict.py)

## Two ways to reach the same answer

Use the [paired laboratory](../README.md). N is 33358336, W is 32670721, P is 33363969 and Z is 33358343. The other six observers retain what they receive. Count N's new receipts after W commissions the starting answer $(1,1)$. Run either **PZ then PN** or **ZP then ZN**. The original reader finds $(1,0)$ or $(1,2)$ for the first command respectively. Both paths end at $(2,2)$.

Write $d,e$ for P,Z or Z,P respectively. A letter funds one unit. Clear it before admitting another. Both programs are set in advance. Change only the first command as follows.

| First 28 grants | Remaining 28 grants |
|---|---|
| Original $d N^6 e N^6 e N^{13}$ | $d N^{21} W^6$ |
| Rearranged $N d e N^{24-j} e N^j$ | $d N^{21} W^6$ |

Each command keeps its grant counts per worker, 28 buyer receipts and 14 receipts at N. Every reading below comes from a separate run of the indicated program. No observer gets a command list or an announcement at the 28th grant.

| Program | Whose signed books differ between the two paths? | First useful comparison |
|---|---|---|
| Original | N, P, Z | N's existing decoder gives the answer by receipt seven. |
| $j=1$ | Nobody | Even the local positions of the grants agree. |
| $j=2$ | Z | Z issues to 33358338 just before or just after its 13th new receipt. |
| $j=3$ | P, Z | The order also changes at P. |
| $j=4$ | N, P, Z | N receives its 12th new receipt from Z or P respectively. |

At $j=1$ the laboratory payment lists differ only by exchanging two pairs of payments, numbers 10 and 11, then 82 and 85 including commissioning. In each exchange the moved payments touch no book in common with each other or the payments they pass. The laboratory can distinguish its two programs. Its list positions supply no observer clock.

## Ask the question physically

Give N six further units one by one. This restores the same setting while advancing N by three receipts. Among the nine calibrated settings, the **last four signed entries through the third receipt** give nine distinct words. The last three give only six. This detector needs no trailing issue marker.

Every run includes this final inquiry. On the $j=1$ pair, also try inserting it after the first 28 grants. N now reads $(1,0)$ or $(1,2)$ at receipt 17. Its final answer stays $(2,2)$ at receipt 34, compared with receipt 31 without insertion. The external laboratory chooses when to ask. On the pair without insertion there is no way to locate which path was taken from those ten books, even after the final inquiry.

**Why moving the correction matters.** Keep the original seven correction grants last. Place the three ordered donor choices anywhere among 18 N grants before that correction. From a known starting clearance, N's signed prefix through receipt 14 always fixes the intermediate answer. The [check](strict.py) exhausts $9\times16\times\binom{21}{3}=191{,}520$ labelled placements. The rearrangement above also moves correction grants.

This establishes control of a readable distinction using ordinary funded transfers. The pulse order changes, and the inserted inquiry costs three receipts. The [quantum clock comparison](../PAIRED_GENERATOR.md) still needs the same evolution and elapsed-time law with and without a middle registration. The paired census probabilities do not apply automatically to these two selected paths.

Run `python3 -IBS strict.py` and `python3 -IBS read.py` here. The reader checks 4,368 matched payments in 24 runs. With the reference dependencies, `python3 -IB acquire.py` rebuilds both mounts and compares all records after decompression.
