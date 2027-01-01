# Do measured dispatches determine a delay?

**2b · level-indexed repair v0.1.** Knowing which dispatches carried a signal can still leave the ordering of two elapsed times open. Two comparisons on the [eight-register experiment](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/README.md#which-dispatch-carried-the-report) show exactly where that happens. The final example tests a different preparation on the [bounded Level 202 run](README.md).

[The relay test](RELAYS.md) isolates the clock comparison at 23 and 40 and traces each trip through the intermediate observers.

## Eight registers, two trips

On the [signed records](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/registered.json.gz) call the first report to 40 of a particular credit at 19 receipt $j$, and the first report back to 19 of $j$ receipt $n$. At each end, count turns by working issues through its one live door. Use [directed matches](../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/dispatch.py) to identify which working issues could have carried those reports.

Let $X$ count completed turns from the chosen launch at 19 to $n$, and $Y$ count completed turns from $j$ to the chosen reply at 40. Give the working issues regular spacing at each end, 1 at 19 and $g>0$ at 40 in 19's units, within one trial. Let $a,b$ be the fractions of the local turn at which $n,j$ respectively arrive. Both are strictly between zero and one. Summing the two intervals from dispatch to receipt cancels the unknown relative origin. The result is

$$
L=X+a-g(Y-b).
$$

This comparison excludes the turnaround at 40 and the wait before launch at 19. It includes service at intermediate registers. The constant spacings are hypotheses.

**Word 4222, all 40 settings.** Only one working issue qualifies on each leg. The two pairs $(X,Y)$ are $(4,1)$ and $(6,1)$. The two-turn difference in counts allows **all three signs** of the duration difference. Hold every working issue date fixed. Label issue $r$ at 19 by $r$ and issue $s$ at 40 by $1.001s-1/2$. On the four-turn comparison take $a=b=1-\epsilon$, on the six-turn comparison $a=b=\epsilon$. For $\epsilon=m/8004$ the difference six minus four is

$$
2-(1+1.001)(1-2\epsilon)=(m-2)/2000.
$$

The [replay](phases.py) verifies strict causal order for $m=1,2,3$ using integer arithmetic. It carries the greatest assigned ancestral date along each signed book and each matched payment. Every assigned date strictly exceeds this maximum, so the remaining events can be inserted in order. The numbers witness alternative conversions of the same journals. They have no independent physical calibration.

**Word 2422, all 38 settings.** Observer 19 counts eight turns for each return. Choosing the first possible working issues gives $(7,1)$ twice. Choosing the last ones gives $(7,1)$ and $(6,2)$. For this latter question the difference first minus second is

$$
(1+a_1-a_2)+g(1+b_1-b_2)>0.
$$

No shared receipt phase or numerical gain is required. The replay checks existence of strictly ordered working issues at the same example gain and offset. This is a prediction common to every admissible conversion in the stated family. A change of which dispatch is being timed changes the question.

## What a late reply can miss

At the q97 B cut give three extra units in the [inquiry protocol](README.md#a-question-and-a-reply), one each at 14, 31, 44 or two at 31 and one at 44. Run without the extra at 131, with it at the close containing $A_{28}$, or with it at the close containing 131's credit 117. The last close occurs at 118 in both runs.

| Grant at 131 | 50’s mark at 131[108] | 135’s mark at 170[101] | First reply to 131, both settings |
|---|---|---|---|
| None, check 121 | 212 vs 213 | 118 vs 120 | (124, 103, 123) |
| Late, at 121 | 212 vs 213 | 118 vs 120 | (123, 103, 122) |
| Early, at 118 | 212 vs 213 | 117 vs 117 | (121, 100, 119) |

Each triple gives 131's return credit, 170's mark, and 131's credit reported there. The earlier mark at 131 survives both interventions. The distinct reports at 170 survive only the late one. Looking at the return triple alone loses that distinction in every row. The [six preparations](control.json.gz) use three separate pair registrations and both traversal orders with matched signed journals.

Run `python3 -IBS phases.py` and `python3 -IBS control.py` here. Run `python -IB control.py --acquire` in the model environment for the six native preparations.
