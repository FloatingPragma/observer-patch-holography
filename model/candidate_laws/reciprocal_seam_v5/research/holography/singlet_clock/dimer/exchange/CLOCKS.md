# Can the holders date the exchange reading?

**2a · Additional test.** On each [junction](PLAN.md) use the
same starts, stops and contact order on fresh calibration copies.
Hold the other contacts. Count each matched comparison from
release, including waits. Give the reader the junction and the
two possible fields, and withhold the date and field choice.

Use two clocks separately. Put a vacancy at the centre among
neutral singles. On the other copies put one negative among
neutral singles at the first seat on the third arm. All homes
report the final location. The clocks share the contact schedule
and its calibration. They use different launches and answers.

A calculation of the ideal distributions suggests both clocks
separate all dates from 0 to 90. Test this over both choices of
field. Calibrate with the whole generators. Check fresh grouped
draws from the Collider at release, counts two and three, the
first possible interference, the selected stop and its two
neighbours, and count 90. Use $2^{20}$ copies per histogram.
Test whether a misplaced stop of one count in either bank breaks
the agreement. Give a simultaneous uncertainty and keep any ties.

This test asks for local counts on matched preparations.
A claim about proper time would require a comparison to a
duration standard that holds across changed sources.

The [returned signal](echo/README.md) times two passages
of each tested link from a phase change at the sender.
It agrees with both clocks when inactive links pay their
electric price.

## What the holders read

The [two banks](dates.json) each recover all 32 dates.
Each junction supplies eight dates at each of two fields.
A shift by one count in either bank breaks
the agreement in all 16 comparisons at the two exchange
stops. Both banks use the holders, manifest, links and
Collider columns in the [exchange test](README.md).

For each instrument compare the observed frequencies with
the [whole matching calibration](clocks.py) in seat order.
Try both fields. Keep
every field and date for which every entry differs by at
most

$$
\sqrt{\log(2\cdot640/.01)/(2\cdot 2^{20})}+10^{-9}
< .002369 .
$$

The 64 histograms give at most 640 binomial marginals.
Hoeffding and the union bound give simultaneous sampling
coverage of at least 99% for these clocks. The last term
allows for rounding to twelve places and normalization.
The [independent replay](test_exchange.py) compares both
calculations throughout the range.

Take the largest home difference for any two **different**
dates and either field at each date. The smallest such
difference exceeds .0189 in all four instruments. Thus
two dates cannot fit one histogram within this allowance.
An observation outside all intervals would refute the
calibration at this resolution.

The vacancy cannot distinguish the two fields. All marks
on its copies have zero charge, so every swap leaves the
links fixed and the price contributes one common phase.
The charge clock also admits both settings at counts zero,
two and three. At three the largest predicted change is
about .000602, below the allowance. The field is unique
in the other 20 charge readings. This independence of
the inferred date from the choice of field covers the two
registered preparations and the count range tested here.

With the [module prefix](../README.md#reproduce) run
`python -m "$m.exchange.clocks"`.
