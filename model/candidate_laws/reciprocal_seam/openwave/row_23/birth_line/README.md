# What sets the onset for an intact charged birth?

**The first charge-transfer line predicts exactly where the induced
interaction falls to half in the weak limit.** The pair stays on its
birth bond. Its two addresses interfere with the sign that enhances
the work one colour pays after another writes. At equal electric costs,
the original birth keeps equal address probabilities throughout the
undriven exchange. This selects a minimum bright frequency of one radian
per exchange action for either electric timing. Detuning moves the
line, and the predicted half point moves with it.

[Design](DESIGN.md) · [Actual prices, clicks and work](records.json) · [Results](comparison.json) · [Derivation](PROOF.md) · [Finite algebra](Birth.lean)

## Which observers compare what?

Use the [rank-49 service](../../row_30/collective-wiring.json) at
1557806150 and 1557806151 on release `20261203-electric-seams-v1`,
Level 202 radius 7,904, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
The archive authenticates the two holders, enrolled routes and strict
service. The pulse and work measurements are simulated expectations on
copies. Use the entire [strict birth](../../../SPEC.md#material-repair-and-booked-measurements),
both private coins and both locations, without selecting a lowest line.
Apply the one dressed exchange continuously on that bond. Park all
other exchanges and the face step. A neutral contact measures elapsed
exchange action by its bright fraction sin²(t/2).

Keep the original [three-colour return](../../row_04/released_phase.py).
The prebirth flux is 13/17 oriented from the vacancy toward the double
in electric thirds. The two outcomes differ by three. On separate
copies, also add one lower and three colours on the seven available
exterior holders. These are all 140 placements with that extra neutral
content, three fixed colours and two seats reserved for the probes.
The initial field is the unique gradient with the recorded charge
divergence on this chart. The [search](contacts.py) compares exact
fractions. Exactly one addition gives equal prices with fluxes +3/2
and −3/2. The extra lower is at 1557806169 and the extra colours at
1557806856, 1557806857 and 1557806859. The lowest prebirth flux in
the search is −33/68. Retain that case as a detuning control.

Writer A at 1557806904 visits the empty exterior seat 1557806148
across the birth seam and reverses after each exposure. Reader B at
1557806171 pays the electric work of one exchange across that seam
on each terminal copy. The reader clears the endpoints without
crossing the seam, leaving a vacancy opposite B. The setup and
restoration have their own costs. The [operation check](contacts.py)
includes all affected bonds, with and without the writer and after
either exchange of the target words. A sharp direct write increases
B's cost by exactly 1/9 of a work unit.

## Independent scale and held probe

On calibration copies the two holders compare which one carries the
lower before and after one, two and three actions. The first two
switch probabilities give a frequency Ω. The third checks it. On
unmarked copies they also compare the lower's occupation. The
equal-price preparation alone keeps both probabilities at 1/2
throughout the exchange. The other two show oscillations.

Now give the writer a fixed window of 32 actions with pulse widths
ε d exp(−su) at remaining midpoint times u. Apply the final write
without dwell with probability ε. Compare B's mean price with an
otherwise identical undriven copy. The gain C is the difference
times 9/ε. Separately report immediate starts and starts delayed
by half a measured period. Their mean removes the unknown initial
oscillation phase. At equal prices the two starts agree separately.
The timing is held fixed across probe rates for each preparation.

The [two electric conventions](../../row_02/charged_recoil_grating/README.md#what-the-electric-field-remembers-during-release)
use a E²/18 per exchange action with a=1 or 1/2. At the held inverse
rise time **s=1.015** the last column gives (C−1)/(C(0)−1) using
the independently predicted static excess. The prediction for this
column is Ω²/(Ω²+s²). No gain is fitted.

| Return | a | Ω from the simulated line | Static excess | C from the simulated work | Fraction retained |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 1 | 1.029598 | .444937 | 1.225671 | .507198 |
| Original | 1/2 | 1.007481 | .242657 | 1.120441 | .496341 |
| Equal price | 1 | 1 | .500000 | 1.246308 | .492615 |
| Equal price | 1/2 | 1 | .250000 | 1.123154 | .492615 |
| Lowest flux | 1 | 1.199138 | .241820 | 1.140892 | .582632 |
| Lowest flux | 1/2 | 1.053320 | .203095 | 1.105320 | .518577 |

At spacings 1/16 and 1/32 take twice the gain at ε=1/4000 minus
the gain at ε=1/2000. The table uses 1/32. At both spacings all five
tested speeds fall on the predicted side of half. Maximum gain error
against the weak prediction using the measured widths is below
7 × 10⁻⁹. The discrepancy from the continuous prediction stays below
0.000034 at the finer spacing. These comparisons use rounded
expectations. They make no finite-shot precision claim.

## Scope

The two start times matter off resonance. In the lowest-flux bank
at a=1 the separate readings at 1.015 are 1.234579 and 1.047205.
Each launch is included with equal weight before reading the detector.
An individual arbitrary start need not give the stated half point.
With a permanent mark of the initial address the induced effect
vanishes. The same holds with exchange parked or the charged content
placed outside a vacant target. A separate two-level absorber with
the same signed launch, gap and matrix elements would agree.

This establishes an intrinsic onset **within the intact two-word
release**, including a timing-independent minimum in exchange units.
The mere presence of a strict pair does not activate that release.
Primary service on two singles is quiet. The exchange dwell, parked
environment, choice of exterior returns and initial phase comparison
are supplied. The transition conserves total charge. The minimum on
one seam gives no lower bound across [other mobile sectors](../charged_sectors/README.md).
Identifying the physical interaction scale in the wider
[published test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
therefore remains open. The [maintainer's ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
allows different mechanisms for the same observed outcome.

From the research repository with Python, NumPy, SciPy, SymPy and Lean run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.birth_line
d=model/candidate_laws/reciprocal_seam/openwave/row_23/birth_line
python3 -B -m "$m.measure"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_birth"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Birth.lean")
~~~
