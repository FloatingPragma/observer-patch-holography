# Can another energy calibration separate the two pushes?

**Every reader of the same two target panels and discharge gets
identical input after AA, AB, BA and BB.** Even direct loading gives
that input. The incoming receipts distinguish all four donor orders.
The ambiguity concerns a specified meter on level-indexed repair
v0.1. The identity of the excitation and the final law remain open.

## 2a · What the meter sees

Use the [signed target experiment](README.md) at 32676884. Hold the
initial sign and intake priority fixed. Give the reader both complete
price and door panels taken on copies after slots one and two, every
bilateral payment word during discharge and the cleared panel.
Withhold the donor labels and the preparation words. This tests
whether the target's measured response alone can serve as a
calorimeter. It is a retrospective comparison on the [same
books](books.json.gz).

For each of three signs and both priorities all five inputs agree,
field by field. The first and second panels differ from one another.
The reader sees the additional work. Reinstating the target's own
receipts identifies the donor in each slot by the three payments
on its incoming contact. Direct loading gives no such receipt.
Even the cumulative number of preparation receipts ties the four
donor orders at six. Donor recognition alone supplies no independent
measurement of the energy imparted.

## What this rules out

Suppose each A adds a fixed momentum \(a\), each B adds \(b\), and
the same initial momentum and rest mass apply on all copies.
The impulses may differ in direction and magnitude. Assume a common
inertial frame and \(E^2=M^2+c^2|p|^2\), with rest energy \(M\).
These are the hypotheses under test. The payment rule supplies
neither the impulses nor that dispersion relation.

Write \(u=p_{\rm initial}+a+b\) and \(d=a-b\). The three final
momenta for AA, AB and BB are \(u+d,u,u-d\). Therefore

\[
 E_{AA}^2-2E_{AB}^2+E_{BB}^2=2c^2|d|^2 .
\]

An arbitrary common function of the recorded panels gives the
same value three times. Its second difference is zero. Thus no
such function can recover exact squared energies for **any two
distinct additive impulses** on this branch. This extends the
[work-count comparison](README.md) to nonlinear calibrations and
requires neither rest nor perfectly opposite pushes.

For a uniform absolute error bound \(\epsilon\) on each inferred
**squared** energy, the triangle inequality gives
\(\epsilon\ge c^2|a-b|^2/2\). Equivalently, at least one outer
squared energy exceeds the middle one by at least \(c^2|d|^2\).
A common estimate must miss one endpoint of that range by at least
half its width. The bound is attained when \(u\) is perpendicular
to \(d\) and the estimate bisects the two values. No momentum scale
is measured here, so this gives no numerical mass or detector error.

A discriminating experiment needs a new response, for example an
independently timed coast after release, with the donor records
withheld from that reader. Changed internal energy, losses to the
guide and impulses that depend on the previous slot also escape
the fixed-branch calculation.

From the repository root run
`python -m pytest -q model/candidate_laws/level_indexed_repair/test_inertial_panels.py`
to compare the panels and independently decode both incoming orders.
