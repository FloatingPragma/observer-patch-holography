# One bit predicts three reports that pair counts miss

**2a and 2b · [Record reader](triples.py) · [Opening and payment replay](../../openwave/clock_response/paired/INTERVAL.md)**

H keeps the Y number it learned at each receipt from P. At receipts **68, 75 and 122** H asks whether that number equals the one at the preceding receipt **from P**. Write 1 for yes. After two yes answers at H 662999, the fraction with a third yes rises from **4/7 to 5/7** when the idle command moves. At H 1728345 the fraction falls from **4/4 to 3/4**. Every pair of the three answers has the same distribution under the two programs at each H.

This test uses the parity idea in Qingyun Qian's [PC-11460 proof](https://github.com/QingyunQian/OpenProblemHunter/blob/0b3883641ece81157a00e3c54f8cd799bd6b7c5e/problems/PC-011460-result/proof.md). The [community result](https://github.com/OpenRSI-Foundation/physics-commons/issues/6746) concerns quantum instruments. Here all three reports coexist in an ordinary book and a classical rule predicts them.

## Which records are compared?

Use the [two placements and source](../../openwave/clock_response/paired/README.md) with H registered to Y. Give F each extra stock from 0 through 23 once per program. P groups its receipts between consecutive triples of issues. Each group used for the early comparison contains one receipt from H. H counts its receipts from P. Keep these two local counts separate. At the three gates after groups 66, 90 and 114, A splits four units between F and Y by feedback from P. I gives two to each. The [apparatus](../../openwave/clock_response/paired/replay.py) releases the unused allocations after 138 and settles.

The command order, placement and equal census weights are supplied. The observers can compare their dated records retrospectively. A live delivery of the comparison bit to H before action would require a channel and a timing check.

## How to predict the answers

Call the placements 0 and 1 in the order shown below. Index the four positions 61 through 64 by 0 through 3. P finds the sole position $r$ with no receipt from F. H finds the sole position $c$ where the Y number increased and keeps the number $m$ at 64. P reports the indicated bit of $r$.

| Placement | P | H | Possible $(c-r)\bmod 4$ | Bit from P | $b$ |
|---|---:|---:|---|---|---:|
| 0 | 662994 | 662999 | 2, 3 | low | 0 |
| 1 | 1728332 | 1728345 | 0, 2 | high | 2 |

For fixed $c$ the two candidate positions differ in that bit. H can therefore recover $r$. The offsets are the [observed position relation](../../openwave/clock_response/paired/README.md). For the remaining memory, P counts $n$ receipts from F through group 36. H can predict P's fallback value on this panel by the equality

$$
\ell = 1+(\lfloor n/3\rfloor\bmod 3)
     = 1+((\lfloor m/3\rfloor-[c>b])\bmod 3).
$$

Brackets mean 1 if true and 0 otherwise. Use H's expression in the prediction. The reader checks P's value separately. Compute positions modulo four,

$$
c_1=c+\begin{cases}\ell&r=0\\-r&r>0,\end{cases}
\qquad
c_f=\begin{cases}
c & \text{AAI},\\
c+[r>0]\,(\ell-r) & \text{AIA},\\
c_1 & \text{AAA}.
\end{cases}
$$

The first active command exchanges the missing position with zero, using the stored alternative when starting at zero. Two consecutive active commands restore the starting position. With an idle between them the second command can need the fallback, as in the [interval calculation](../../openwave/clock_response/paired/INTERVAL.md#which-memory-survives).

* At 68 predict a repeat if $r=2$, or if the first command gives Y one unit and either $c=2$ or placement 1 has $c=1$. The one-unit condition is $r=3$ or $(r=0,\ell=1)$.
* At 75 predict $[c_1\ne2]$.
* At 122 predict $[c_f\ne1]$.

These equalities are finite calibrations. The dates and the early response rule were found on AAI and AIA. The same first two answers and the $c_1$ rule for 122 were set aside for a check on the existing AAA records. All 96 development triples and 48 AAA triples agree. The AAA openings reuse the same panel. This tests a different program on archived records. Generalization to fresh openings is open.

## Why the bit matters

For AIA at H 662999, openings 9 and 10 have identical full local operation and mark prefixes through receipt 64 from P. Their last answers differ. At H 1728345 the same holds for 0 and 1. In all, five and six distinct prefixes respectively allow both final answers. Thus even with the placement and program known, zero extra bits cannot give certainty at that cut. One suffices. Ignoring the correction in AIA misses eight final answers per placement.

## Why keep the triple?

The columns count complete words on the same trials.

| H | Program | 000 | 001 | 010 | 011 | 100 | 101 | 110 | 111 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 662999 | AAI | 3 | 4 | 0 | 7 | 0 | 3 | 3 | 4 |
| 662999 | AIA | 2 | 5 | 1 | 6 | 1 | 2 | 2 | 5 |
| 1728345 | AAI | 0 | 4 | 3 | 7 | 3 | 3 | 0 | 4 |
| 1728345 | AIA | 1 | 3 | 2 | 8 | 2 | 4 | 1 | 3 |

The first difference AIA minus AAI adds one to each odd word and removes one from each even word. The other placement reverses the signs. Omitting any answer pairs an even word with an odd one. Conversely, fixing all three pair tables forces the difference to flip sign across every edge of the binary cube. Just one more number, for example the fraction of odd words, fixes the whole table. Pooling the placements equally erases even that distinction.

The total variation distance at either placement is $8/(2\cdot24)=1/6$. Any single forecast used for both programs misses at least one by $1/12$, attained by their midpoint. This concerns the three selected answers. H's full prefixes for the two programs overlap at receipt 94 and are disjoint at 95 on both panels.

**Timing control.** The exact bit at 122 does not license a single increase in every four-contact window. H 662999 sees increases at both 121 and 124 on AIA opening 11 and AAA openings 7, 15 and 23. No physical duration or coherent phase follows from the counted repeats.
