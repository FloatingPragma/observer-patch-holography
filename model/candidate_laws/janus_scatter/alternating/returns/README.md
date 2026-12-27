# Can two local cycles time a return?

**Janus Scatter · Agreement · 1, 2a and 2b.** Yes, in counts of local comparisons, within the tested interval and preparation. On 80 homes neither of two repeating readings alone gave a unique count. Together they gave 440 unique counts out of 480. Using a spare circuit gave 478. In both remaining cases the neighbouring reader resolved the tie.

Both clocks use the same ordering of local deliveries. The data do not establish an independent unit of proper time, a spatial range or a particle. The final law remains open.

[Plan](PLAN.md) · [Reader](clocks.py) · [Experiment](trial.py) · [Counts](results.json) · [Checks](test_clocks.py)

[A second vacancy](SECOND.md) can make two marks six entries apart look identical. A [two-bit correction](CORRECTION.md) recovers the missed count. A different readout using only turns delivered to [twenty listeners](RECEIVERS.md) reconstructs the middle of both paths.

In a [race between the uncorrected rhythms](RACE.md) the two events reverse order. A clock explanation that permits missed steps needs an independent bound on how many were missed.

## 1 · A disturbance that stays on one circuit

An occupied contact carries a negative second sign and a tag of either sign. Prepare all contacts occupied except one. Every author then sees at least two occupied inputs. The [transfer](../../law.py) moves every tag and the vacancy back one slot, negating each tag. The [inferred contacts](../echo/CHART.md) close these paths after five or six transfers. This predicts every slot from the first incoming triples. All agreed through the last receipt on 300 launches and two full controls.

## 2a · Which readings identify the disturbance?

With three occupied inputs the author always reverses its turn from two entries back. The two starting signs are positive, so quiet turns repeat $--++$. A home with a vacancy keeps its earlier turn instead if the three preceding neighbour turns agree.

Compare the sets of homes that depart from quiet. A single vacancy visits homes $x,y,z$ first. The three sets are $\{x\},\varnothing,\{x,z\}$. At $y$ one preceding neighbour differs from the other two. At $z$ they agree. At $x$ the first departure reappears two entries later. The contact charts have neither triangles nor squares, so $x,z$ identify the path through $y$. Its two successive edges determine the sense of the turn, and hence the incoming slot at $x$. This argument assumes the two constant senses under comparison.

The reader pooled only those three sets. All 600 launch and sense combinations had distinct signatures. None agreed with the full control. The reader identified all 300 actual starts and the direction, then predicted every later vacancy checked on the sign channel. The [failure of first responses](../echo/BLIND.md) for a lone occupied signal still stands.

## 2a · A clock made of two local readings

At the marks in the [plan](PLAN.md) the home reads two turns from its neighbour outside the vacancy circuit. That pair advances by $Q(a,b)=(b,-a)$. Each of its two other incident circuits supplies a tag vector. If $T$ shifts a vector forward one position and reverses the signs, a reference circuit advances by $T$.

The home reads three adjacent positions at once. They are the tag arriving at the home, the tag it sent on the preceding entry, and the next tag sent by its neighbour on that same entry. Consecutive triples overlap in two positions after alignment. This gives a complete $m$-position vector in $m-2$ receipts. Reject absent or contradictory tags. The two windows do not overlap. On 20 homes the opening mark needs later deliveries for this retrospective reading.

The interval reader gets just the two stamps. It tries every count from zero to the maximum possible on the chart. The answer is a residue class modulo the least common multiple of the reference periods. A full five-cycle has period 2 or 10, and a full six-cycle has period 1, 2, 3 or 6. With the quarter cycle the modulus exceeds the tested maximum unless $T^2$ fixes every included vector. That exception requires constant tags on each orbit of a two-place shift. Two of 32 five-cycle patterns and four of 64 six-cycle patterns qualify. On 80 homes a return at 5 then ties with 1 and 9, or a return at 6 ties with 2 and 10.

| Homes | Returns | Quarter alone unique | First tag circuit alone | Both | With spare |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 60 | 0 | 59 | 59 | 60 |
| 80 | 480 | 0 | 0 | 440 | 478 |

Every set contained the withheld count. The first stamp alone predicted every tie in the combined readings. Counts include 120 returns at five and 360 at six on the larger chart. These are exact checks of the booked records. They are not independent samples of a physical duration.

## 2b · What two readers can check

After the planned test, intersect the sets from the two consecutive homes visited on the 80-home chart. They time different laps of the same circuit offset by one transfer. Equating the two periods is a hypothesis tested against both withheld counts. Two references at each home give only **three** distinct tag circuits between them. The homes share the circuit on the reverse side of their common link.

With the first tag circuit and the quarter cycle the readers together resolved 235 of 240 launches. With both tag circuits they resolved all 240. For starts 61 and 218, homes 30 and 55 respectively admitted 2, 6 and 10. The other home in each pair admitted only 6. Each home took its own readings. The intersection is a comparison after settlement.

Advance the final quarter reading one extra step. It always excludes the true count, but only 425 of 480 individual comparisons with one tag circuit reported no answer. Even the two readers together admitted a common wrong answer in five launches. With the spare they rejected the shift in every launch. This last result is not guaranteed. A one-step error requires an odd displacement relative to the true count. A five-cycle forbids it since five sign reversals negate every tag. All three reference circuits have length six in 60 launches. A six-cycle can have odd period when opposite tags disagree. For example, alternating signs are fixed by $T$. Common miscalibration can then survive every comparison.

## Replay

Set up the [Collider kernel](../../README.md#replay). In the repository root run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.returns.trial "$KERNEL"
python -B -m pytest -q model/candidate_laws/janus_scatter/alternating/returns
~~~

Compare the parsed output to the [counts](results.json). Each digest covers the canonical Collider lines with line feeds in booking order, checked against independent Python settlement with ready order cycling by seed. The count rows give the delay, four numbers of compatible intervals in table order, the number with a shifted quarter and one tag circuit, then frequency. Joint rows give the sizes of the two intersections without and with the spare, the same two with the shift, then frequency. Alias rows give start, home, its alternatives and the other reader's alternatives.
