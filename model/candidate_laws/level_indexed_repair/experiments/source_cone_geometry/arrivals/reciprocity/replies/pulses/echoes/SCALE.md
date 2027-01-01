# Can each of 527's two input patterns measure the same duration?

**Only with equal lengths for successive whole calls within an opening**, if each pattern can read the duration on its own with a fixed phase table and one gain per opening. The [outside comparison](OUTSIDE.md) supplies enough distinct alignments to prove this despite the common factor three in the two periods. It also shows an obstruction. The raw count of incoming payments fails that test.

This is a follow-up calculation on level-indexed repair v0.1. The final law remains open. The result is a uniqueness test for a specified class of clocks. It supplies no duration in seconds, no common rate across preparations and no proof that physical time belongs to that class.

The [three-reader comparison](../source/SHAPE.md) also uses consecutive gap ratios. Here the two phases are read in one book, the cycles have different lengths and the graph can force uniformity even with one isolated increment.

## 2a · What 527 actually sees

Take the 26 ordinary-priority openings in the [same Level 3 archive](OUTSIDE.md#1--what-is-supplied). Opposite priority repeats the payer sets. The three training messages define the cyclic patterns as before. After each intake and triple of issues, identify the rotation of the last 144 omission bits from 520 and the last 321 from 524 separately. The left has one cycle and the right has three. Label the phases by the **start** of each trailing window. Each next call moves them forward one place in their respective cycles.

Start at the close of call 329. The first right window then starts at call 9, after the [eight-round bound](OUTSIDE.md#project-the-service-onto-the-two-paths). The interval of interest is the gap from the close of one call to the close of the next. The [reader](scale.py) recovers the phases from each trailing history and checks the successor relation. The test lengths below are retrospective.

## 2b · Let the calibration change between openings

Write \(a_i>0\) for the left table and \(b_j>0\) for the right, with 144 and \(3\cdot321\) entries. In opening \(s\) allow two arbitrary positive gains \(A_s,B_s\). Suppose both meters assign the same length to every paired gap,

\[
       D_{s,t}=A_s a_{i(s,t)}=B_s b_{j(s,t)} .
\]

An arbitrary overall unit is therefore allowed even within a pair of openings with the same message. The table for one input has no access to the other input, its message, a lap count or preparation history. Distinct gains may absorb any constant change in the two meters' rates between openings.

Compare each gap with the one that follows. The gains cancel. Pairing phases \(i,j\) at the first gap implies

\[
       \log a_{i+1}-\log a_i = \log b_{j+1}-\log b_j ,
\]

using successors within each cycle. Draw an edge between these two log increments. There are 1,107 vertices. The measured alignments starting at the same local call in every opening give the following graph.

| Consecutive gaps per opening | Vertices in the component of left phase 0 | Other vertices |
| ---: | ---: | --- |
| 209 | 1,105 | Two isolated, 902 and 903 |
| 210 | 1,106 | One isolated, 903 |
| 211 | 1,107 | None |

Number the left vertices from 0, then the right vertices from 144 in template order. With 210 gaps, the large component contains the entire left cycle. Its common increment must vanish because the sum around that cycle is zero. Summing around the remaining right cycle then forces the isolated increment to vanish too. Each phase table is constant on each cycle, which proves uniform gaps in every opening. Conversely these constants can be matched by gains.

This threshold is exact for uniqueness of the **whole tables up to cycle constants** on these records. With 209 gaps right phase 903 never appears as a gap start. Set all entries to one except that entry, which can have length two. This passes every comparison at 209 and fails at 210. The alternative changes an untested gap. It need not change a length in the shorter data.

### What changes with finite accuracy?

Suppose the absolute log mismatch between the two scaled table entries on every observed gap is at most \(\epsilon\). Use 211 gaps. The difference of two mismatches is at most \(2\epsilon\) in magnitude. The graph diameter is six, so the range of all log increments is at most \(12\epsilon\). On a cycle of length \(p\), let \(S\) be the sum of any \(k\) consecutive increments with \(0<k<p\). The complementary sum is \(-S\). Comparing the means of the two arcs gives

\[
 |S|\le 12\epsilon\,k(p-k)/p\le 3p\epsilon .
\]

This bounds the log ratio of two **table** entries on one cycle. The proof estimates no instrument error from the payer data.

### Which time readings pass?

A count of the payments from 522 gives one per whole call throughout the comparison. That is a supplied common drive. In contrast, the gap following call 371 in the ordinary first encoding of zero contains two receipts at 527. The gap following 515 contains one. The left phase is identical because the separation is 144. A fixed left table with one gain in that opening must make an absolute log error of at least \(\log(2)/2\) on one of those gaps if asked to read the incoming credit count.

The actual credit count is itself a counterexample to a broader inference. Let the assigned gap length depend jointly on both omission bits at the next intake. Three minus their sum reproduces the credit count, agrees with all the payer records and gives unequal lengths. Knowing both current phases predicts those bits. The extra premise that each stream can measure a shared physical duration independently remains open.

Run `python -IBS scale.py` for the graph, missing phase and receipt counts.
