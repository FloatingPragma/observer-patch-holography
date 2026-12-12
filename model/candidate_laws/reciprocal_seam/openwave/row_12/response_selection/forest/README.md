# Which charge can observers recover from a return?

Give the receiver only the material records. Let every booked link start with a sharp reading and stay unread, with no field evolution between contacts. If the operated links contain no cycle and both routes start with the same local inventories, **all positive colour charges give exactly the same detector probabilities**. This holds for every choice of final material detector. A second observer who reads the electric links can distinguish the charges directly.

[Proof and scope](THEOREM.md) · [Lean arithmetic](Forest.lean) · [Collider checks](checks.json)

## A loop that resolves one third

On the two ten-link circuits starting at Level 202 observers 1557806850 and 1557806862, the [five-stock comparison](../../complete_code_circuit/README.md) circulates three colours and one lower weak stock together with a neutral stock. In weak units each link reports $1-3x$ for colour charge $+xe$. A coherent comparison with an idle route therefore retains the sharp-link interference exactly at $x=1/3$. The Collider checks the signed shifts. Interference requires a supplied coherent controller.

The minimum for that cancellation on a ten-link ring is 40 exchanges across the compared routes. Replace the neutral upper weak stock by a vacancy and skip vacancy pairs. The four remaining stocks attain the bound, at the cost of losing the five-label material selector. With the same 40 bookings, omitting one colour gives $+1/3$ and omitting the lower weak stock gives $-1$ on each link.

## One free field step changes the test

On the complete Level 1 sphere, observers exchange a stock with a vacancy on each of several disjoint seams. They allow one field step and undo the exchanges. They compare the returned electric readings with an idle copy, and the magnetic flux inferred around the faces. Eight outgoing exchanges suffice to pick out one third. Shorter and longer settings pick out different charges.

| Colour charge giving a silent return | Fewest outward exchanges with one lower weak transfer | Returned flux on face 11 at the deployed coupling, in raw units | Minimum squared electric excursion in weak units at the silent coupling |
|---:|---:|---:|---:|
| $1$ | 2 | $+2/3$ | $2$ |
| $1/2$ | 4 | $+1/3$ | $7/4$ |
| $1/3$ | 8 | $0$ | $16/9$ |
| $1/4$ | 12 | $-1/3$ | $27/16$ |

The settings in the table are nested. The shortest one-third test uses seam indices 95, 40, 93, 67, 36, 3, 43 and 74. [All settings, owner pairs and controls](field.json) · [Classification and lower bounds](THEOREM.md#one-field-step-on-the-complete-level-1-sphere)

For any number of lower weak transfers, disjoint full exchanges and their inverses can select exactly 17 positive ratios. In lowest terms these are $p/q$ with $p+q\le 7$. The deployed coupling passes the one-third test. Neither the shortest return, the largest denominator nor the smallest squared field excursion in the table selects that coupling independently. The result identifies which preparations resolve the declared response. The source of the fraction in [OW-12](../../README.md) needs an independent reason to select it.

## Reproduce

From the repository root use Python 3, Node and the sibling Collider checkout. Set `ARCHIVE` to the [release observations directory](../../../../RUNS.md#local-data-and-collider). The first command also runs offline with the saved ring geometry when `--archive` is omitted. The full-chart calculation requires the Level 1 files.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_12/response_selection/forest
python3 -B "$d/check.py" --archive "$ARCHIVE"
node "$d/field.mjs" --archive "$ARCHIVE" --ldc ../large-defect-collider
node "$d/../../complete_code_circuit/check.mjs" --ldc ../large-defect-collider
(cd Lean && lean -DwarningAsError=true "../$d/Forest.lean")
~~~
