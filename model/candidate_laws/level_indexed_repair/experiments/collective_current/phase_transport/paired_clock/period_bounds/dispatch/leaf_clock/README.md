# What W can tell about N's clock

**Observer comparison (2b).** W (32670721) sees its own ordered issues and
receipts from the commissioning grant onward. N (33358336) counts cuts
`C_j` at lifetime receipts `2 + 14j`. Use the [same laboratory](../MEMORY.md)
and its two mounts. W gets no commands, breaks, N clock reports or ticket
order. We tell W only that the run ended after a whole number of commands.

**W can count all completed windows.** After the opening 0,5,1, write one
bit per issue, recording whether a receipt immediately preceded it. Every W
receipt in this drive leads straight to one issue. [The reader](read.py)
spells out the bit sequences of [all 144 transitions](../exterior_clock/read.py)
from nine possible starts. Each path earns one count on completing a
command. Keep every compatible path as a pair of position and count.
Subtract their common minimum after each bit and add it to a running total.

Exhaustion from the commissioned start gives 2,111 reachable sets and 2,601
steps. Every residual count is zero or one. In all 80 sets allowing a finish,
every finished path has the same residual. Induction on the bits therefore
gives the count at any promised finish, even with no bound on run length.
During a run the reader need not recognize a finish.

**Can W place each cut?** For a complete book, keep every matching path
through every command and discard those that cannot reach the end.
On both archived tours and three rotations, all paths agree on W's last
issue received by N through each cut. N confirms all 8,090 comparisons
across the two mounts.

**A five-command control breaks that agreement.** Both A (`PZ WZ PN NP NN`)
and B (`PN WN ZN PZ ZP`) restore the start and give the same 137 W operations.
[Native runs](aliases.json.gz) ABA and BAB give identical 414-operation W
books including commissioning. The last W issue received through a cut and
the first W receipt sent after it enclose that cut in strict causal order.

| Run | C₃ | C₈ | C₁₃ |
|---|---|---|---|
| ABA | W78 … W81 | W221 … W222 | W352 … W355 |
| BAB | W84 … W85 | W215 … W218 | W358 … W359 |

Suppose only that N's windows have equal positive duration. Then
`C₃ − 2C₈ + C₁₃ = 0`. Consequently `W81 − 2W218 + W355` must be positive
on ABA and negative on BAB. No deterministic dating of W's book alone
can do both, even allowing a separate origin and positive scale in each
run. Additional recorded reports could distinguish the runs.

Run `python -IBS check.py` for the proof and ticket replay.
With the laboratory dependencies, `python -IB acquire.py` repeats the four
acquisitions and compares their decompressed bytes.

## If each direct receipt also reports N's credit

[Marked reader](marked.py) takes the book of **one** registered leaf
and the N lifetime receipt count carried by each N payment. Check the
implication with `python -IBS marked.py`. This uses the stipulated serial
drive to calculate what the marks would say. Actual delivery needs
registration of N and that leaf.

At the first mark at least `C_j`, let r be the preceding local receipt with
mark m. At a known finish use the last receipt below the cut if necessary.
For P and Z the last local operation through the cut is r+1.
For W, take the first `C_j − m` issues to N before the next receipt, or all
of them if fewer. Use the last of those, defaulting to r+1. In each case
the most recent issue to N through that position is the last one N has
received by the cut. The local position uses the drive order. Only the
matched payment gives a causal bound.

The check exhausts all 144 endings and all 2,304 possible adjacent
commands for each leaf. The last mark lies from `C_j − 2` to `C_j` and the
next command starts reporting by `C_j + 2`, so no more context is needed.
A mark alone does not acknowledge a particular reply. For P and Z the last
causal issue always immediately follows a receipt carrying mark n. The
same grant runs straight back to N, paying credit n+1. For W the last
causal issue is the kth return to N since its preceding mark n. The check
verifies credit n+k on every transition, with k from one to three. These
are predictions to compare with N's matching receipt, using the serial
drive. No separate acknowledgment message was supplied.

Even all such marks can hide N's issue count.
For instance P sees identical books on NZ WN ZW
and NZ ZN WW, but N reaches cut two after 105 and 106 local operations
respectively, counting from the end of commissioning.
