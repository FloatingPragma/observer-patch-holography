# Restarting the clock at the chosen return

**2a · Level-indexed repair v0.1.** A, C and D report their last doors. When those three readings recur, a counter at Q helps select which return to compare. At that return restart the **same** rule from the records there. On all twelve tested openings, B’s first two answers have exactly the joint frequencies of independent draws from the doors compatible with the exterior. On the third comparison **B always returns to its starting answer**.

| B repeats its starting door | First comparison | Second | Third |
|---|---:|---:|---:|
| Independent conditional draws, expected per 1,980 starts | 864 | 864 | 864 |
| Restart from Q’s two digits | 864 | 864 | 1,980 |
| Use the first digit alone | 864 | 546 or 666 | |
| First exterior return | 108 | | |

[Prediction](PLAN.md) · [Reader and native test](clock.py) · [First-return experiment][first] · [Four-reader apparatus][four]

[Three schedules on exactly the same records](MEMORY.md) give 108, 864 or 1,980 third returns. On the schedules using Q, counting the exterior matches and Q's increment distinguishes the two choices at the first wait.

## Which records?

Keep T–Q–P–A and the four-reader path of the [reference preparations][four]. Use Level 2 and both bounded Level 202 placements, both choices of D's neighbour and both input priorities. Change only T’s initial surplus from 5,400 to 72,000. There are no later grants. Each release settles with 4,011 to 4,113 entrances to A, without overlapping trips.

Number A's receipts from P. At each entrance register the preceding last issues at A, B, C and D. The [trip reader][reader] matches the complete books by directed payment order. After matching, remove B’s door from the information supplied to the selector. Registration of those cuts is an input. This is a retrospective comparison of books. No delivery of all the reports to one reader by the cut is assumed.

**Q’s count.** Use P's last receipt from Q before P issued the payment to A. Match the issue at Q. Through that issue Q counts receipts from T plus payments to P. This mark precedes the entrance along a matched chain. Q has no input from B directly. Its count need not be statistically independent of the path.

**Enrollment.** On entrances 82–136 count how often each exterior triple of A, C and D occurs. Call this number $d$. Three triples occur once, eleven twice and ten three times. Use every entrance 137–2,116 as a start, giving 36 complete tours. Keep the rest for later comparisons.

## A rule that restarts

Read the two low base-$d$ digits of Q's count, $j$ first and $k$ second. For $d=1$ use two zeros. Count later matches of the same exterior triple, starting with one. Take the first match satisfying both conditions.

1. The number of matches through this one is $j$ modulo $d$.
2. Q's digits there are $(k,-j-k)$ modulo $d$.

Start over at the chosen entrance. The next decision uses its own exterior and Q’s count there. It needs no saved initial digits or lag index. The exterior may change between matches. The rule is supplied and uses a clock condition at the destination. It never asks which door B used.

## Why two lags agree

The [four-reader tour][four] visits every allowed quadruple exactly once per 55 entrances. At fixed exterior, number these visits cyclically by $i$ modulo $d$. Each corresponds to a different B door. This correspondence is used in the proof and checked when scoring.

On the archived 5,400-unit releases Q’s mark increases by **521** per 55 entrances when D touches C and **509** when D touches A. The longer native test checks every such difference across entrances 82–3,601. Both strides are coprime to $d^2$. Thus at each fixed visit $i$ the 36 starts sample every digit pair equally. Candidate matches satisfying condition 1 recur once per tour. In at most $d^2$ tours one also satisfies condition 2.

On the joint labels the comparison therefore implements the permutation
$$
 (i,j,k)\longmapsto(i+j,k,-j-k)\pmod d.
$$
The next three B positions are $i+j$, $i+j+k$, then $i$. The first two are jointly uniform given $i$ because they determine $j,k$ uniquely. This proves the full triple table, with each possible ordered triple occurring $36/d^2$ times per exterior. The number of repeats at either first lag is $24\cdot36=864$. The third step restores both the door and the clock digits. The permutation preserves the uniform census, so starting afresh at an endpoint gives the same rule and the same population of labels.

**Resolution.** With every entrance of a whole number of tours counted, exact joint uniformity needs that number divisible by both four and nine. Hence 36 tours are minimal. A deterministic description predicting the next two answers from the present exterior, B door and a further label needs at least $d^2$ such labels at each fixed start door. These digits attain that bound on the periodic comparison. Counting matches and registering the exterior during a wait are additional operations.

## What fails without the second condition?

Taking the first match gives three repeats per 55 starts, one for each singleton. Using only condition 1 gives the right first frequencies. Once the starting position and the first answer are known, their cyclic difference determines $j$. This fixes the wait. At the destination the new low digit is determined too, since the difference between Q marks at these positions repeats every tour. So just $d^2$ of the $d^3$ possible triples occur. The second repeat count is 546 when D touches C and 666 when D touches A.

For an isolated redraw the conditional averaging operator is a projection. Its third power gives that same average. The measured three-step return acts as the identity. Thus even exact agreement for both first lags, with a rule that restarts, leaves memory detectable in the third reading. This test establishes a selected comparison on paid records. It supplies neither a physical relaxation time nor an excitation energy.

## Replay

Run `python3 -IBS clock.py` to make the periodic predictions from three archived tours. This mode extrapolates the measured clock increments. Run `python3 -IB clock.py --native` with NumPy and a C compiler to regenerate the longer records using [the original acquisition][acquire]. This checks both service traversals, a digest for each full release and an independent reconstruction of all seven journals. It verifies the extrapolation before scoring the measured records. Overlapping starts are counted exactly, with no inference of independent samples.

[first]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/release/collar/README.md
[four]: ../../../experiments/tidal_shape/reply_area/four/README.md
[reader]: ../../../experiments/tidal_shape/reply_area/four/read.py
[acquire]: ../../../experiments/tidal_shape/reply_area/four/acquire.py
