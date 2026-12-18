# Can the receiving home supply the turn?

**2a · The receiving wait alone misses a difference.** Under the
Loom transport calibration, even a different distribution of angles
for every receiving wait, booking, load pair and crossing count
fails a comparison on the arriving charges. The comparison uses the
active signs in the [four level 2 deliveries](ROUTE_CLOCK.md).
It keeps the port and link rotations of the incoming hand throughout.
It tests only the central phase. Loom is a candidate.
The final law has not been found.

[Reader](arrival_phase.py) · [Checks](test_arrival_phase.py)
· [Transport](TRAVEL.md) · [Local signs after repair](SEAL_CLOCK.md)

## 1 · Two waits for each arrival

Receivers 0 and 319 compare signs through local write 52 or the
earlier stop. Count each of 7,425 shared signs once. For every
arrival find the last trigger of the receiving home, using preparation
if none occurred. Count its subsequent writes through arrival.
Separately count A writes on the incoming hand from its own last
reset. Every transfer triggers both endpoints. Thus the hand can
change homes only on the last write of this interval. Follow all
exchanges in that write in contact order.

Keep the 7,237 signs for which the origin and destination differ.
Record the opening load at the origin and closing load at the
destination. Of 2,698 arrivals retaining a vacancy or double, 342
have A greater than one. The other moving hands started as singles
or lost their charge. These names refer to loads in the record.

## 2a · Test all common angle mixtures within each group

Use the [calibrated analyser](CLOCK_FIT.md) with offset b and complex
coefficient c. For \(X=(\Re c,\Im c)\), one angle gives
\(b+X\cdot(\cos\phi,\sin\phi)\). Every mixture therefore has plus
probability \(r=b+X\cdot v\), with \(\|v\|\le1\). Give each booking,
receiving wait and load pair a separate v. In the second comparison
split again by the number of exchanges. The null allows separate
random angles with a common distribution in each group. It requires
conditionally independent signs. It does not cover a common hidden
random draw or a different distribution at every address.

Forecast p with the supplied angle \(A\pi/6\). Skip groups with
constant A modulo 12, where a common angle matches exactly. In every
other group choose \(q=b+X\cdot w\) by approximately minimizing
expected log loss under p. Neither forecast uses any sign value.
With \(u=(p-q)/(q(1-q))\), the sign likelihood ratio of p to q
has expectation \(1+(r-q)u\) under r. Hence the log expectation
of the product over this group is at most
\[
  \sum (r-q)u \le \|g\|-g\cdot w,\qquad g=\sum X u.
\]
Subtract this upper bound in every group and a numerical allowance
of \(10^{-6}\) overall from the observed log ratio. The resulting
score has exponential moment at most one under the null, even for
an inaccurate optimizer with interior q. The checks integrate all
16 sign patterns of a small example with a deliberately poor w.

| Arrivals | Total | Used | Score | Used after split | Score after split |
| --- | ---: | ---: | ---: | ---: | ---: |
| Retained charge | 2,698 | 2,266 | 10.375 | 1,763 | 8.388 |
| Vacancy | 1,338 | 1,147 | 5.128 | 885 | 4.164 |
| Double | 1,360 | 1,119 | 5.247 | 878 | 4.224 |
| Single at opening | 4,390 | 4,350 | 231.407 | 4,334 | 233.265 |
| Lost charge | 149 | 40 | −0.020 | 27 | −0.225 |

For these ten comparisons the 5% family threshold is
\(\log 200=5.2983\), by Markov's inequality and a union bound.
The combined charged group and the singles clear it. Neither sign
of charge does so separately. The groups overlap. These are
retrospective tests on familiar records. The threshold covers
only this table.

Allowing an additional error of at most \(\epsilon\) in each null
probability costs \(\epsilon\sum |u|\). In the split charged test
the sum is 272.185. At one percentage point the score remains above
5.66. At two points the test is inconclusive.

## 2b · What does the difference identify?

The incoming phase has predictive content even after the recorded
port and link turns are supplied to both descriptions. A receiver
that also knows the origin's reset history can reproduce the forecast
by computation. A phase accumulated in flight and this calculation
remain tied. The [full-turn ambiguity](SEAL_RETURNS.md) also remains.
Neither an independent proper duration nor a particle species follows.

Run `python -B -m model.candidate_laws.unison_loom.arrival_phase`.
