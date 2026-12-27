# Can collisions carry a finite group beyond its original circuits?

**Janus Scatter · 1 · Sign operation only.** On an unlimited regular patch the least number of negative incoming signs on a positive background that can translate is **six**. One group repeats its entire pattern one chart step away after 592 exchanges. The group retains every slot orientation and repeats this shift indefinitely. For five signs or fewer every history is periodic in place.

This is an exact calculation of the local operation, under an extension with no corners and no stop. The [sphere experiment](README.md) has corners and stops. It cannot observe 592 exchanges. The chart below specifies contacts. It gives no physical metric, velocities or particle count. The final law remains open.

[Selection](PLAN.md) · [Enumeration](regular.py) · [Independent check](test_regular.py) · [All nine rules and the one-bit bound](CLASS.md)

## How to specify the chart

Use two kinds of homes $A(x,y),B(x,y)$ for integer $x,y$. The three contact offsets in their cyclic order are
$$
e_0=(0,0),\quad e_1=(1,0),\quad e_2=(0,1).
$$
Slot $k$ at $A(a)$ meets slot $k$ at $B(a-e_k)$. A configuration lists just the negative **incoming** contacts. At each home send all three signs one slot forward if the majority is positive and one slot back otherwise. Cross the contacts. This is the [decoded rule](../RETURNS.md) in Scatter and its Routed control. Every individual turn and crossing is reversible. It preserves the number of negative signs.

The part starting on A always visits the opposite kind of home from the part starting on B. They can never collide. For either part, write the address as $a$ on A and as $-a$ on B. For an occupied slot $k$ at coordinate $u$ the next address is then
$$
(e_j-u,j),\qquad
j=k+\begin{cases}+1&\text{one negative at the home},\\-1&\text{otherwise}\end{cases}
\pmod 3 .
$$
A translation means a nonzero common integer displacement after a positive even number of exchanges, with no change of kind or contact number. All tests are on finite, nonempty support.

## A group that moves

Start on A with the six triples $(x,y,k)$
$$
(0,0,2),\ (0,1,0),\ (1,1,1),\ (2,1,1),\ (3,-1,1),\ (3,-1,2).
$$
At 592 subtracting the original triples from the sorted new triples gives $(0,-1,0)$ in all six positions. There is no earlier even translated return. The two-step rule commutes with translations, so the same displacement repeats. Every intermediate phase repeats too. There are finitely many phases, so their diameter has a common finite bound. This establishes transport of a bounded pattern even though every isolated negative turns around one face.

The checker also gives eight other examples found in the search. These are witnesses, with no claim to list all moving patterns.

| Exchanges | Displacement |
| ---: | ---: |
| 592 | $(0,-1)$ |
| 2,754 | $(0,2)$ |
| 3,162 | $(0,-2)$ |
| 3,390 | $(-3,6)$ |
| 5,568 | $(0,1)$ |
| 6,534 | $(1,1)$ |
| 6,750 | $(0,-3)$ |
| 9,702 | $(-9,9)$ |
| 16,532 | $(0,1)$ |

## Why a smaller group cannot move

A finite search within a box would miss widely separated initial positions. Instead consider the **first meeting** between groups. To justify the enumeration, temporarily follow each negative through its local permutation. These labels are used only in the proof. Start a component at each negative and join components when their members have inputs at a common home.

1. Before they join, different components evolve separately against the positive background. Whenever they first meet, both are in phases of lower-size histories. Place one phase against the other in every translation giving at least one common home and no repeated slot. A simultaneous meeting of three components can be assembled by two such joins at the same instant, before turning.
2. Keep the union and every subsequent phase up to translation. To compare shapes subtract the first occupied coordinate in lexicographic order, preserving slot numbers. The reflected update reverses a common displacement. Thus a first shape return at an odd step cancels its displacement when repeated. For even returns check the displacement directly. The checker verifies each return in the original coordinates and fails if it cannot close a cycle within the stated search bound.
3. By induction the stored phases include every actual join. Some proposed joins could have met earlier. Checking them too only enlarges the set. With finitely many negatives there is a last join if any occur. The remaining separate groups each return in place, so their union repeats after a common multiple of the periods. Reversibility takes that equality back to the start. The two sublattices can be combined in the same way.

The table counts stored shapes and their cycles under the reflected update, including phases of proposed joins. The last column requires return to the original kind of home. It bounds an individual joined group. Separate groups may need a common multiple.

| Negatives | Shapes | Cycles | Longest return |
| ---: | ---: | ---: | ---: |
| 1 | 3 | 1 | 6 |
| 2 | 18 | 1 | 18 |
| 3 | 318 | 14 | 24 |
| 4 | 6,159 | 171 | 90 |
| 5 | 142,272 | 1,928 | 2,316 |

No moving case is possible below six. In particular removing any one of the six initial negatives destroys unbounded transport. This is a severe limitation on robustness. The calculation does not establish stability in a fluctuating background or identify the group with an excitation of an observer field.

## Replay

From the repository root run

~~~sh
python -m model.candidate_laws.janus_scatter.motion.regular
python -m pytest -q model/candidate_laws/janus_scatter/motion/test_regular.py
~~~

The first command enumerates the smaller groups and checks the moving examples. The second also follows the examples on the two explicit kinds of homes using triples of signs and the local rotation in the executable law.
