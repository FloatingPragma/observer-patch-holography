# Identical local activity can cover different returns

Register 123596 receives from 123599, 123609 and 129331 in
that order. It pays sides 1, 2 and 0 in that order. This same
six-entry word occurs three times in a row at credits 122,
125 and 128. All six bytes agree, including the payload bits.

* Between 122 and 125 it pays 123599, which pays it back.
* Between 125 and 128 it pays 123599 again. The payment chain
  goes on to 123592, returns to 123599 and ends at 123596.

The second return has twice as many transfers. **Can one infer
a duration ratio without assigning every contact the same
delay?** In this example the ratio must be two even when each
directed contact has its own delay for each pair of endpoint
words, provided that delay repeats. The uniform payment counts
at the centre hide this difference.

This is an exploratory comparison on the [ordinary records](REPLIES.md)
of level-indexed repair v0.1. The final law remains open.
[Exact calculation](repeated_words.py) · [First group](replies.json.gz)
· [Second group](turnbacks.json.gz)

## 2a · Selection and scope

Take the same 17 even registers and twelve windows. At each
register take every triple of consecutive intake completions
with the same word. A word gives the incoming slots in order
and the immediately following issues, up to three. Require
a two-payment return on one interval and a four-payment return
on the other, following immediate payments on matched tickets.
Three triples qualify. In all three the shorter path comes
first and every intake and dispatch at the centre has width
three. The two paths above occur on seed 86065.

## 2b · What the surrounding books force

Within three working contacts of the centre give each intake
completion an unknown date. Use only matches inside this panel
and this single settlement. Compare two repeatability assumptions.

* **Receipts.** A delay can depend on the directed contact
  and the ordered receipt bytes at both ends.
* **Whole word.** It can also depend on the immediate issues
  at both ends. In particular a departure may depend on the
  direction the local hand has reached.

The recorded tickets select the endpoints. Their ordinals
and earlier histories do not enter these two delay rules.
A repeated type has one positive delay. Allow different
delays in the two directions. An assignment exists because
one comparison unit per immediate transfer respects the orders
and every match. No comparison unit is identified with a second.

| Seed | Register | Credits | Receipts | Whole word |
| --- | ---: | --- | --- | --- |
| 86059 | 129376 | 105, 108, 111 | 2 | 2 |
| 86065 | 123596 | 122, 125, 128 | 2 | 2 |
| 86067 | 129376 | 73, 76, 79 | 2 | Ambiguous |

Each number gives the second duration divided by the first
in **every** assignment satisfying the indicated assumptions.
The first two rows exclude a clock giving a fixed increment
for the repeated local word under either assumption.

### Check the implication

For two occurrences of the same type from $a$ to $b$ and
from $c$ to $d$, the dates satisfy

$$
T_b-T_a-T_d+T_c=0.
$$

Take consecutive occurrences of each type. Reduce these
integer equations with rational arithmetic, retaining the
multipliers. For a triple $A,B,C$ the checker reconstructs
the proposed identity $3T_B-2T_A-T_C=0$ directly by adding
the original equations with those multipliers. Thus the
positive first interval forces the ratio. No duration is
fitted. In the 86065 whole-word case the sum uses 73 equations.

A failed reduction alone would leave the last case open.
The checker also constructs a second assignment. It changes
a free date and back substitutes, then scales every change
so the largest absolute shift is a quarter unit. Every
immediate delay remains positive and every local order is
preserved. The checker verifies the shift on each repeated
type. The two intervals on 86067 can be 2 and 4 or 2 and
33/8 under the whole-word assumption.

### What one more calibration buys

Keep seed 86067 as the target. Add just one of the other eleven
ordinary openings on the same panel. Allow separate origins and
a separate overall choice of time unit in each opening. Require
that after that choice the delay for a given directed contact
and the two whole words repeats across the two openings too.

Each of the eleven comparisons forces the ratio two. The
calculation gives every intake a separate identifier in its
own run. It equates only repeated delays. Thus the extra
constraint concerns the apparatus across preparations. The
additional book alone cannot justify that constraint. The
single-run counterexample remains valid without it.

Run `python -IBS repeated_words.py` in this directory. The
calculation uses the complete selected windows. This tests
the implications of repeatability. A physical time standard
would have to establish that premise or distinguish these
assignments independently.
