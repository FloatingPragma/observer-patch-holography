# Can one observer measure the response of a boundary?

**Observer 15 can distinguish two independent load transfers in a
controlled comparison. It can also miss a change of entropy at 12
entirely.** On this preparation the change first appears in 15's
journal when a copy arrives. A count of possible causes fails a
separate [test of the area calibration](BALANCE.md).

The distinction matters for [gravity](../../REQUIREMENTS.md#gravity).
A distant field reading can establish that a source has an effect.
To use it as a survey of a physical boundary we still need an
independent relation to transverse distance at fixed proper volume.

[Two probes](PLAN.md) · [Branches](BRANCH.md) · [Ordinary starts](ORDINARY.md)
· [Fresh readings](FRESH.md) · [Checks](test_rim.py)

## 1 · Which readings influence a later repair?

Take the [six ordinary L0 starts](../crossing/RESERVE.md) and
keep every sign with another active write. Count π/(6 ln 3) per
active write on each origin's reference clock. The labels compare
protocol events. There is no physical flight time calibration here.

Use the earlier reports, including the meters and ballots, to
predict the next order if just that sign were reversed. Then run
[Reply](../law.py) again from initialization. Change only the one
detector uniform to a value near the other end of its interval.
The law still determines the sign, the appointments, every transfer
and consent. All 175 chosen inputs produced the opposite reading.
These are dependent comparisons within six spheres.

| Comparison | Number |
|---|---:|
| Eligible reads | 175 |
| Unchanged next orders and unchanged active data apart from the sign | 121 |
| Changed next orders | 54 |
| Changed signed transfers on that next write | 16 |
| A separate detector responds one write after the transfer | 12 |
| Different stopping writes | 7 |

[All comparisons](response.json) · [Receipts](ordinary_receipts.json)
· [Delivered records](ordinary.npz). There were another 38 reads
on the final writes. At 54 of the 121 silent comparisons every
neighbour also closed single. Then the three incident load differences
vanish and the sign drops out of every priority. More generally the
hand resets to the same preparation. If the orders stay fixed, all
later active measurements agree by induction with common draws. The
journal still preserves and shares the original sign.

At the first changed transfer the gain predicts the closing meter
difference to within $5\times10^{-16}$ in these paired executions.
Four pairs have no further common active write. On the other twelve
a different home records a changed field while its own partner order,
words and signs through that write agree. The set of homes that read
a hand has already changed by the response write in all twelve pairs.
In two pairs it first changes on that very write. We do not pair
later signs by their position in the random stream.

## 2a · Can the responding observer tell which transfer happened?

In the first case on 2010001, changing the read at 9 on write 2
changes the transfer on 9–19 on write 3 by one. On write 4 the
closing differences at 1 on its three edges are −0.10235, 0 and
+0.10235. The first pair used the same meter errors. With fresh
errors of standard deviation √3 these effects are small.

[Freeze two predictions](forecast.json) for the selected home in
each case. Use the delivered earlier transfers and first opening
contrasts under the [link calibration](../../unison_loom/reader.py).
The observer reads three closing meters less its own transfers and
three complex trace pairs. The classifier receives only these
15 real readings and two predicted means. Choose the nearer one.
In a second task assign both readings to the two means.

| Task | Expected correct | Measured | Fair guessing upper tail |
|---|---:|---:|---:|
| One reading, equal prior | 13.21 of 24 | 14 of 24 | 0.271 |
| Assign both | 6.85 of 12 | 8 of 12 | 0.194 |

[New receipts](fresh_receipts.json) · [Deliveries](fresh.npz) ·
[Scores](score.json). Every fresh meter error enters the running
law on the designated write, including any effect on later repairs.
The same records enter both tasks. Neither comparison establishes
performance above chance. The hypotheses and calibrated means are
supplied. This is a test of resolution given that assistance.

For means separated by Euclidean distance $d$, the respective
Gaussian success probabilities are $\Phi(d/(2\sqrt3))$ and
$\Phi(d/\sqrt6)$. The earlier `fresh_success` in
[the selection record](response.json) uses $\Phi(d/(2\sqrt6))$
for distinguishing a noisy difference from zero. It is a different
decision problem.

## 2b · A second sensor for two transfers

In a separate [controlled test](PLAN.md) on L0-1990003, X and Y
change two offers on write 3. The actual gain differences from the
baseline are +X on 11–16 and −Y on 1–5. A third setting Z changes
a pulse on 12–13. Observer 15 touches neither transfer. It reads
corners 4, 5 and 9 and the edges to 10, 5 and 6 on write 4.

Use the imaginary parts of the two corner traces in
$P=(4\Im T_3-6\Im T_2)/25$. Let K be the change in the closing
meter since write 3 less the recorded gain on write 4 in the
lower endpoint's convention. Between settings the common errors
cancel. The [oriented ring force](../../unison_loom/BALANCE.md)
gives an independent prediction for each closing difference.

| Reading at 15 | Change from X | Change from Y |
|---|---:|---:|
| P at 4 | +0.046161 | 0 |
| P at 5 | 0 | −0.075663 |
| P at 9 | 0 | 0 |
| K on 10–15 | +0.046161 | 0 |
| K on 5–15 | 0 | +0.075663 |
| K on 6–15, withheld | −0.046161 | −0.075663 |

The third difference equals the negative sum of the first two K
differences. Every prediction from P agrees within $10^{-10}$.
The two independent columns give a determinant of 0.003493 in the
first two meter coordinates. Changing the gain of either meter
rescales it. The two columns measure sensitivity to these two
transfers. No angular or length calibration was inferred.

Two of the first eight runs settled at write 4. We retained them.
As [planned](PLAN.md), another eight exchange the offers on 6–16
on write 4. All reached write 5. In this second panel at corner 9
the size of the X response increases by **0.269% and 0.353%** in
the two complex traces when Y is present. Multiplication by a
phase alone preserves magnitude. The calibrated link dynamics
predicted both increases. The interaction is only 0.00116 standard
deviations in a difference of four independent readings along the
predicted direction. Matched errors make it visible in this test.

[Responses](field.json) · [Deliveries](delivered.npz) ·
[Receipts](manifest.json) · [What this implies for entropy and area](BALANCE.md)

## Reproduction

Run the archived tests from the repository root. The four generators
require Node and the sibling Collider checkout at the revision in
the receipts. They verify every array when a prior archive exists.
The forward service runs the pinned Collider on every repair.
An independent native ordering must match the full settlement.
The checks cover those two legal orders.

~~~sh
python -m pytest -q model/candidate_laws/unison_reply
(cd Lean && lake env lean ../model/candidate_laws/unison_reply/rim/Survey.lean)
python -m model.candidate_laws.unison_reply.rim.run ../large-defect-collider
python -m model.candidate_laws.unison_reply.rim.branch ../large-defect-collider
python -m model.candidate_laws.unison_reply.rim.ordinary ../large-defect-collider
python -m model.candidate_laws.unison_reply.rim.fresh ../large-defect-collider
~~~
