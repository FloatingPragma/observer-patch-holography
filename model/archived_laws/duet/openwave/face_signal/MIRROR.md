# A different arrival time at equal cost

[Checker](mirror.py) · [Controls](mirror.json) ·
[Matched cancellation](TRIGGER.md)

## 2a · Hold costs and marker fixed

Begin all three arms at the same [blank opening](TRAIL.md) with the
pair at 0 and 10. Before moving the sign along the indicated path,
pay one half on each arrow of the second column, in order. Compare
the specified branches with ready contacts, tag 4 and strict setting 0.
As in the [depth measurement](DEPTH.md), the very next face 4 question
marks the origin. Return to free proposals immediately.

| Arm | Preparatory payments | Path to cancellation |
|---|---|---|
| A | none | 0→1→2→9→18→13→12→11→10 |
| B | 9→2→3, 18→8, 13→18→8→17 | 0→1→2→3→8→17→12→11→10 |
| C | 2→1→5, 9→19, 18→13→14 | 0→1→5→19→14→13→12→11→10 |

The receiving singles and final pair have the same specified work
labels. Their probabilities can differ. The direct contacts into the
marker group, both listeners' initial incident edges, marker, complete
reserve vector, load list, divergence and total edge cost agree. Earlier
history labels can distinguish the paths. The A minus B difference of
the incoming edges is exactly $s(c_6+c_7)$ in Duet's face orientations.
The first unstable prefix occurs at move 8 in A, 3 in B and 7 in C.
Only A waits for cancellation to enable its first release.

## Compare the next write of 6–15

| Arm | Only possible sequence | Work per event | First listener | Mean questions to write |
|---|---|---|---|---:|
| A | 3, 8, 1, 9, 5 | 1, 1, 1, 1, 1 | 15 | 37.183–45.028 |
| B | 0, 10, 2, 11, 4 | 1, 1, 1, 1, 1 | 6 | 37.183–45.028 |
| C | 3, 9, 5 | 3, 1, 1 | 15 | 22.310–27.631 |

Every row ends with the identical signed edges and $e_{6,15}=-s$.
Either listener can read the time of this write on its own questions.
For A and B the penultimate event is private to one of the two,
so they exchange order as in the [four-release comparison](TRIGGER.md).
The same clock proof gives absolute expected first-arrival gaps at
least 7.436 questions and 2.266 ticks for these two arms. For C the
spare units at successive stages are 1, 4, 5. Summing the stage bounds
$b$ to $b e^{j/16}$ with $j$ the current spare units gives disjoint
mean durations at the **same** end event for C and A. This is an
analytic prediction. The free five-stage sample in [DEPTH](DEPTH.md)
uses A alone. Branch probabilities for all three specified preparations
are in the receipt. No likelihood of ordinary spontaneous production
is inferred from these selected paths.
