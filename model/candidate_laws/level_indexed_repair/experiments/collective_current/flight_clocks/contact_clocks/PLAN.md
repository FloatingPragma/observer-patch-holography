# Forecast who pays together

**2a · Observer measurements.** Run level-indexed repair v0.1 to ordinary
clearance. Use whole levels 0, 1 and 2 and the bounded Level 202 patch.
Keep placement 1 and the ordinary collectors. Use hand seeds 7451,
7452 and 7453 with initial holdings 2, 3 and 6 respectively. Repeat
with reversed receipt priority. No holds, later grants, tags, extra
clocks or changes of service. Keep every opening. Repeat by reverse
traversal and compare with the scalar executor.

An intake is a maximal run of receipts at a working station. A sender
pays two listeners L and R in the first three issues after the same
intake. Take every such pair, including those in a triple. Use all
six ordered pairs of listeners around sender 0. Also take the sender
across side 0 of observer 0, with R at 0 and either remaining neighbour
as L. Use compact register indices. These comparisons reuse records.

**2b · Observer agreement.** Remove the sender from the comparison
network. Enrol working registers within three contacts of L that are
strictly nearer to L than to R, and vice versa. No ties, shared
witnesses or cross links. An external ticket keeps only its place
and direction. Retain all the private witnesses' books and L's.
Stop R at the end of the intake containing its second paired receipt.
Use the first two pairs as anchors. Count insufficient pairs, failed
alignment and abstentions. Previous tests on other seeds were used
to design this protocol.

For every further pair, disclose the receipt number at L. Suppress
the corresponding serial on the sender's wire to R, R's later book,
the sender's book, the preparation, payloads and priority in the
estimator. The selection supplies the fact of pairing. Predict for
each of R's other two payers how many payments arrived strictly
before this intake and whether one joined it. A full answer needs
both numbers and both yes or no answers. This also fixes the two
counts through that intake. Compare triple payments around each
sender with both reference listeners in turn.

Allow distinct constant delays on all directed contacts. Use only
matches within the first eight intakes at each end for calibration
and keep R's shorter cutoff. Ignore initial issues and issues after
the third in a run for dating. Require an exact linear certificate
in the two-anchor scale. First try paths of forward payments only,
then allow signed paths. Use shortest paths with ordered contacts.
Use wire order to bracket undated offers. Leave unresolved dates
uncalled. Also run a control with no delay relations learned from
circuits.

Freeze the predictions before scoring. Grade exact hits, errors,
omissions, agreements across reference listeners and the same
comparisons under reversed priority. On full calls test whether
both other payers always join, neither joins or the second anchor
pattern repeats. Extrapolate the two cumulative counts from the
anchors using L's credits, its intake numbers, the pulse number
and, for a stronger control, the withheld sender serial. Shift to
the next pulse and count ties too. Later witnesses can contribute
to these comparisons. This tests reconstruction from paid records.
It leaves the physical duration of an interval open.
