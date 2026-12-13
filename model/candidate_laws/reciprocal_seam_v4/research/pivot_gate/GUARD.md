# Does a constant two-link electric price preserve the gauge detector?

**It breaks the original comparison.** With both active links initially
zero, only the neutral upper reaches the receiver. Choosing the initial
field to admit every outward crossing still leaves a test on the return.
Even when all thirteen booked transitions can return, the absolute link
readings distinguish alternatives that used to interfere.

[Calculation](guard.py) · [Checks](test_guard.py) ·
[Original preparation, calibration and release pins](README.md#the-whole-booked-detector)

## Apply the guard in both directions

Use the same balanced 18–1–3 pivot with the held complement on
18–28–66–25–1. Compare the squared readings f²+g² of 18→1 and 1→3
before and after the outer switch. If they differ, leave both columns
unchanged. Otherwise apply the original coherent pivot. The condition
is symmetric under the switch. Two visits therefore give either the
complete switch or identity. This guard applies to the completed pivot.
It gives no price guarantee on the intermediate routing or external driver.

For input i, outward transfer subtracts qᵢ from both links. Returning
the receiver output k adds qₖ to both. The two equal-price tests are

    Outward     qᵢ = 0 or f+g = qᵢ
    Return      qₖ = 0 or f+g = 2qᵢ − qₖ.

No common f+g admits both colours and the charged lower even outward.
For all within-block positions to pass, the required sums in input order
are **1, 1, 1, 3, −3**. In particular an initially neutral upper needs
+3 to return as a lower. This conclusion follows from the return clause
even though the upper itself can cross at any initial sum.

For the correlated controls use g=0 and subtract f from every oriented
held link. The resulting circulation preserves Gauss balance at all five
reference sites. The six squared readings sum to 23 for a colour and 14
for a weak input in the original preparation. The matched sums change
those totals to 10 and 23 respectively. The matched circulation is supplied
using the transition requirements. No extra phase step is applied.

## What the observers can distinguish

Holder 3 records whether a single arrived, applies the booked turn to
a single and leaves a vacancy alone. Holder 18 counts arrival followed
by return and a plus on each reference blade. The denominator includes
every launch. Absence and refusal contribute no plus. The original
detector leaves both final active links unread. The joint alternative
includes the prepared circulation coherently with the held reference
and traces the two changes instead. A classical subtraction from copied
outcomes cannot restore this interference.

| Initial f by input | Reach 3 | Refused return | Original reader | Joint alternative |
|---|---|---|---|---|
| No guard, all zero | All | None | 9 / 10 / 12 | 9 / 10 / 12 |
| Guard, all zero | Upper only | 4→5 | 1 / 0 / 1 | 1 / 0 / 1 |
| Guard, qᵢ | All | 4→5 | 5 / 8 / 9 | 10 / 10 / 12 |
| Guard, matched sums | All | None | 4 / 8 / 8 | 9 / 10 / 12 |

The entries give chart 30 raw, corrected and joint ranks at tolerance
10⁻¹⁰. If holder 3 leaves no arrival mark, untouched inputs remaining at
18 can also interfere. This yields 1 / 1 / 2 on the guarded zero-link
preparation, still far short of twelve.

The replay compares 904,320 per-launch plus probabilities per setting.
With f=qᵢ the joint alternative reaches rank twelve while one probability
differs by .1. With matched sums the original reader differs by up to
.199219. The final active readings for every zero-draw return equal the
initial pair, whose sums distinguish colours, upper and lower. The joint
alternative instead groups by the two changes, both qₖ−qᵢ. This exactly
recovers the old three interference sectors and reproduces the table
within 5 × 10⁻¹². It requires a different coherent reference and reader.
This calculation does not supply their work or establish gauge forcing
under the unchanged service.

From the repository root run

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot_gate
    .venv/bin/python -B -W error -m "$m.guard" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_guard"

Omit `--mounted` to use the deposited archive.
