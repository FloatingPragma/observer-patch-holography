# Before counting · 2b · a necessary check on an interval clock

Use the previously studied L3 Shuttle start 818010, manifest
`d30b4c6d358bd87cd6df896b75ad78e8cae77994a677c033920d5d2284e808e5`.
Read the same settled history independently from deliveries at 0 and
1279. Fix the [range stations](../transit/RANGES.md) 0, 654, 572,
1204 and 1019. On each station's own active journal take three closes
at 100−k, 100, 100+k with k = 2, 4, 6, 7 inside the existing
[order panel](../transit/ORDER.md). Keep every case.

Count all distinct active home closes strictly between each pair,
excluding the two tips. Primary paths are ordered contacts plus the
parallel corner hop. Compare contacts only and one-hop journal
versions. Record the maximum fraction of homes in an interval layer
to show any approach to saturation.

Test one hypothesis for all three intervals of a given triple.
Their counts, times one common positive weight, approximate flat
timelike diamond volumes to a relative error of at most 10 percent.
Also report exact equality and 20 percent tolerances. These are trial
budgets, with no instrument guarantee. With spacetime dimension d,
counts x,y,z in AB,BC,AC and tolerance p/q respectively, require

    (q+p)² z² ≥ 4^d (q−p)² x y.

Compare d=4 and d=3. Report exact integer violations, including
the raw triples. Check the boundary on equal halves and change one
count to break it. This is a retrospective consistency check on one
event measure and specified paths. It assumes no equality between
journal increments and proper time. No criterion grade.
