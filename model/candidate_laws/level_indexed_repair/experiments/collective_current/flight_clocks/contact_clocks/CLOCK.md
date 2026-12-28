# How much of a clock do the comparisons determine?

## 2a · A reading from one private set of stations

In the [ordinary service](../../../../RULE.md) used for the forecast,
a station starts with at least one unit, never spends its last unit
and receives at most three units per opportunity. Every nonempty
intake therefore forces a payment at the next opportunity. Two
separate opportunities with receipts cannot merge into one intake.
The first three issues after an intake, or all the issues before
the next intake if fewer, go out at the first opportunity. Indeed,
an opportunity issuing fewer than three exhausts the surplus. There
are no later grants or discretionary waits. Ignore initial issues
and any fourth or subsequent issue in a run for dating. Keep them
when numbering payments.

Give each intake \(u\) a date \(t(u)\). For each immediate issue
after \(u\) at \(i\) that arrives in intake \(v\) at \(j\), require

\[
t(v)-t(u)=d_{ij}.
\]

The unknown delay is constant for that direction. This is a class
of descriptions. It has a witness for every such ordinary execution.
For the proof only, assign an intake the index of the half-service
that delivered it. Then all \(d_{ij}=1\), intakes at one station
are strictly ordered, and consecutive offers on the same wire arrive
in strictly increasing order. The estimator never reads these indices.
It uses only local sequences of issues and receipts, matched on each
directed contact by ordinal.

A path gives a signed integer vector of wire counts \(p\). The date
difference along it is \(p\cdot d\). Within the first eight intakes
at each end, follow a tree in each connected component. Each extra
edge gives two paths to one event. Their difference \(c\) satisfies
\(c\cdot d=0\). The [reader](compare.py) eliminates those rows by
integer arithmetic. It keeps R's shorter cutoff throughout.

Write \(a\) for the path from the first to the second anchor in a
listener's private books. If \(p-r a\) lies in the span of the circuit
rows then the event at the end of \(p\) has date \(r\) relative to
the two anchors. This holds for every admissible choice of delays
since the anchor interval is positive. Division is exact. The reader
retains a denominator for each reduced row. It abstains if the path
is absent or proportionality fails. No later edge is used to
enlarge the span. Forward paths still use the early calibration,
which compares paths in both directions.

### Why different contacts can give one unit

On a connected private set with \(V\) stations and \(E\) directed
contacts, the following \(V\) degrees of freedom always survive.

\[
 d_{ij}=\lambda+b_j-b_i .
\]

An arbitrary origin at each station contributes \(V-1\) independent
directions. A common shift of the delays adds one more because the
two directions of a contact have opposite origin differences.
Each circuit row kills all of these vectors. Its endpoint terms
cancel and its signed length vanishes by the execution witness.
Consequently rank \(E-V\) forces the displayed form for every
solution. The round trip on every contact then has length
\(2\lambda\). This result concerns delays. Separate connected
components of the **intake** graph can still have free origins.

The [rank check](rank.py) verifies connectedness, independence by
distinct pivots, and both cancellations. It counts all directed
contacts in the private region, even those without a usable match.
Of 376 private sets across the 188 eligible panels, **350** reach
this rank. They include all 256 sets at stocks three and six and
94 of 120 at stock two. The other 26 have one to seven extra free
dimensions in the equality system. A particular interval can still
be fixed. Only the certificate for that interval is used to call it.

## 2b · From two private readings to an unseen intake

A broadcast makes two payments at the same opportunity. The common
execution witness puts the two receptions in the same half-service,
even though the recipients, their priorities and their local credits
differ. The normalized ratios of any three paired events therefore
agree in that witness. If the private calculations fix a ratio on
each side, both ratios must be the one in that witness. No common
origin, physical signal speed or identification of a receipt with
elapsed time enters the calculation. It has the form of the
[two-anchor cross product](../../../../../../../Lean/Time/ClockComparison.lean#L168).
Here the common event is the paired emission. Its two reception
records are different. Establishing a timelike physical history is
a further premise of the clock interpretation.

For each of R's other suppliers, append its outgoing wire once to a
path ending at the intake funding its offer. No reception at R needs
to be disclosed for this step. Compare the resulting ratio with the
one from L. Equal ratios force delivery in the same intake by the
execution witness. If two consecutively numbered offers strictly
bracket the query, neither can join it. The same applies before
the first or after the last dated offer only when that offer is
actually first or last on the wire. Retain all undated offers as
gaps. This determines both the number of earlier offers and the
presence decision whenever the reader answers.

## A readout change that the books cannot exclude

On the [501st signal](README.md) from 3, 0 and 8 each see credits
1, 4 and 1,501 at the two anchors and the query. The two anchor
intakes contain three receipts at each listener. The query contains
three at 8 and two at 0. The private timing certificates give 500
at both listeners on the scale from zero to one.

Allow a readout delay at 0 of half a transfer whenever fewer than
three receipts arrive together. In the execution witness replace
\(t(u)\) by \(t(u)+f(u)\) with this delay at those intakes and
zero elsewhere. Every transfer still takes a positive interval
\(1+f(v)-f(u)\) and every station retains its intake order. All
payments, labels and receipt numbers are identical. The anchor
interval remains two. The normalized date of the query at 0 becomes
\(500+1/4\) while the one at 8 stays 500.

This alternative leaves the constant-delay class. It shows exactly
where that class matters. Even a fixed total delay permits different
splits between local processing and travel. In common units, assigning
a constant fraction of each transfer to processing and the rest to
travel leaves every total unchanged. An independent record separating
the two operations would test those choices. OPH-09 remains partial.
