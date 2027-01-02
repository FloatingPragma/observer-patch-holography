# A count gate gives all 24 permutations

**2a · Level-indexed repair v0.1 with mounted permissions.** The
[seven-buyer circuit](RUN.md) has four possible pairs of next answers
at U. One additional command G uses local counts at two sites. With
the previous commands it lets the laboratory permute the four pairs
in **all 24 ways**. We ran each of the 24 on all four inputs, under
both receiver priorities on the complete Level 5 sphere and on two
bounded Level 202 scans. All **1,152 later answers** agreed with
the predictions.

This is a reversible action on a jointly readable pair. The
laboratory supplies the opportunities and the timing of the counts.
A classical memory of two bits at the command boundaries explains
the permutation table. The record does not require a quantum phase.

## Two measurements, two local decisions

Use the four preparations, the named buyers, the payer marks and
the separate terminal purchases of [ORDERS](ORDERS.md). In the
Level 202 chart U, B and W are 65180, 65176 and 65178. On Level 5
they are 2034, 2036 and 2032. One command runs from one completed
secondary intake at U through the next, including any immediate
replies. U calls its payers P and S. It reports whether C paid in
the same intake as the next P and the next S under passive service. If those two answers
would be \((1-x,1-y)\) write the retained bits as \((x,y)\).
The clock for each local count is that buyer's book. The laboratory
marks the two service windows.

Apply **both** caps of J, allowing at most two issues by B and one
by W just after P. Count debits in the first dispatch of the command,
and receipts in the regular intake at the final S, before the replies.
The seven available-job counts and next doors at that instant coincide
on all four inputs, as in the earlier K control. The two count pairs
still distinguish the inputs.

| Buyer | First dispatch | Final intake | Permission for G |
| --- | --- | --- | --- |
| B | \(y\) | \(1-x\) | If the sum is one, allow B then H one payment each |
| W | \(2-x\) | \(1+y\) | If the first count is one, allow W then C one payment each |

Neither controller consults a sender identity, the other buyer's
count, an opening label or a target answer to make these decisions.
The values in the first two columns follow directly from the
[earlier derivation](ORDERS.md#derivation). They hold in all 432
occurrences of G, including the ones preceded by other commands.

With neither permission, the next report is 01. The first two
payments change its second bit to zero. The other two change its
first bit to one. The paths are disjoint. The first fires exactly
when \(x=y\), the other exactly when \(x=1\). Thus
\[
 G(x,y)=(x,x\mathbin{\mathrm{XOR}}y).
\]
It exchanges 10 and 11 while fixing 00 and 01. It is its own
inverse. Prior to the immediate replies, discarding the earlier
counts would erase the distinction in these seven reports.

## How much timing the gate needs

Both decisions can actually be computed earlier. B's entries from
the start through P number \(2+x+y\), so it needs the first route
just when that count is even. W already has the first count.
The end of the late window is a different question. On **216 of
432** uses of G, B had no receipt in the final S intake. In 108
of those cases B was authorized to pay immediately afterwards.
Its local book then has the very same prefix just after its two
capped issues and just before its callback. No test of that prefix
can signal the intervening boundary at B. The supplied laboratory
cut is material to the tested implementation. This leaves other
ways of timing the gate open.

## A prediction with an order null

Read words from left to right. Each entry gives U's pair of answers
and in parentheses the number of payments by the seven sites during
the command word. For G the two marks are P3,S3. For GG, GT and TG
they are P4,S4. The number of issued jobs for \(k\) commands from
\((x,y)\) to \((a,b)\) is \(21k+2(a-x-b+y)\), from the same
two possible two-job shifts as in ORDERS. The costs exclude the
separate purchases.

| Opening | G | GG | GT | TG |
| ---: | --- | --- | --- | --- |
| 54 | 11 (21) | 11 (42) | 01 (44) | 00 (42) |
| 3 | 10 (21) | 10 (42) | 11 (44) | 11 (44) |
| 14 | 00 (19) | 01 (42) | 10 (38) | 01 (42) |
| 1 | 01 (23) | 00 (42) | 00 (42) | 10 (40) |

On opening 3 the two orders agree even though on each other opening
at least one later answer changes. The repeated G restores the
complete seven purchase reports for each original input.

## Exactly which permutations were run

T cycles 00, 10, 11, 01 in that order. Conjugating G by the powers
of T gives exchanges of each neighboring pair on this cycle. Three
successive edges form a path, whose swaps generate all permutations.
The old T and J preserve adjacency of this square, whereas G does
not. L and F already belong to the old eight symmetries.

The native program list takes the following short representatives.
The reader checks distinctness and coverage directly.

* Five at one interval use T, J, F, L, G.
* Twelve at two intervals use GG, TT, TJ, TF, TG, JG, FG, LG, GT,
  GJ, GF, GL.
* Seven at three intervals use TTG, TJG, TFG, TGT, TGJ, TGF, TGL.

The number of intervals matters. Each letter is an odd permutation.
At **two** intervals the programs realize precisely all twelve even
permutations. No fixed length using just these letters can give all 24.
The receiver always uses the two next marks after the stated end of
the program. No other output selection is applied.

## Reproduce

Run `python3 -IBS mix.py` for the archived checks and
`python3 -IB mix_native.py` for native reacquisition with NumPy and a C
compiler. Both use the same [prior archive and apparatus](RUN.md#replay).
The SHA-256 of the 1,666,113 decompressed bytes in
[mix.json.gz](mix.json.gz) is
`3bc67c7f7de25173a2cbee02e315fcd04338ea9d57a359698aedc4ac61c9c8b6`.

[Acquisition](mix_native.py) uses the existing native service and
checks the outside compact words by the same digest at the same cut
after 23 lane visits. It checks continuation funding by the same
independent queue. No intervention grants or hand resets are used.
[The reader](mix.py) rechecks the earlier control panel. For every
word it compares the seven local books, interval by interval, to
those controls at the corresponding retained bits. For G it matches
the two-cap K control up to the response, then tests the added
tickets at both ends. It compares all exterior neighbor blocks to
the ordinary run, the passive tail to the correctly phased control,
and all 4,032 terminal purchase records to the independently measured
reports on their respective copies. The answer itself comes only
from U's book.

In total the 576 arms include 1,200 command intervals. All conclusions
are restricted to these four input reports, the registered controls
and the measured exterior repetition. The [larger panel obstruction](ORDER_LIMIT.md)
still applies. Reversibility concerns future answers. Earlier entries
and controller memory can still distinguish different paths.
