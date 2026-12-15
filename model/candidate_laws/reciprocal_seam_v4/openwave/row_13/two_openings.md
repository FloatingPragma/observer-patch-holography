# Can a second free visit open a gap without losing the tags or costing extra?

**Yes on N.** A touching, screened preparation opens with probability
.599996 after two ordinary visits. Both colour comparisons pass on
every ideal trial from release through that stop. The stores regain more
than .020 in the mean at either visit. The [one-visit bound](first_opening.md)
requires extra supply for even 51% success. The difference comes from
the schedule and a coherent preparation of the outer charges.

[Predictions](two_openings.json) · [Interval calculation](two_openings.py) ·
[Independent full charge propagation](test_two_openings.py)

## 2a · Reports to compare

Use the same Level 202 radius 7,904 guide, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park the upper at 1557807087. Number the remaining holders from
1557807085 to 1557806862 as 0…455. Keep the exterior fixed, faces
parked and reciprocal writes live. Count continuing local records
including waits from release before A. These are simulated follow-ups.

On fresh trials stop at release, after A or after B. Test both
alternating triples and ask whether at least one vacancy separates
charges four and five with zero field in between. Both are positive
throughout. Count every attempt. There is no observation in flight.

| Input column | Price on A | Price on B | Open after A | Open after B | Two vacancies after B |
|---|---:|---:|---:|---:|---:|
| 1 | .828020 | .825394 | .349997 | .599996 | .099999 |
| 2 | .846076 | .843424 | .349997 | .599996 | .099999 |

Prices are rounded up. Read them from electric squares and active odd
rates on separate copies. The input may be any mixture or superposition
of the [two low lines](free_pair_gap.md). Apply the same kind of paid
preparation as in the [first test](first_opening.md) to map each line
to its column below. The original lines alone have low joint tag
probability. This operation prepares screened groups, always touching,
with no vacancy at their common cut. It uses no later stopping decision.

The [store balance](mobile_threshold.md) includes the initial pulse
and the actual A to B switch. Cumulative mean loss is the active
mean minus the original input reading h, with .873 < h < .928 in
radians per continuing record. The comparison removes only the fixed
parked contribution. Allow .006 per controlled mean as before. This
leaves over .020 returned for the table. Individual runs need not
return work. Costs of making and resetting equipment and transient
power requirements remain outside this comparison.

## 1 · How to arrange the charges

Use the connected intervals of the links scheduled at A or B,
including singleton holders. No other links are removed. For each
chosen k, the link k|k+1 first acts later than B. Take the four
consecutive intervals ending at k and the four starting at k+1.

| Opening opportunities | k on column 1 | k on column 2 | Weight |
|---|---:|---:|---:|
| A | 129 | 74 | .3 |
| B | 199 | 203 | .3 |
| Both | 131 | 395 | .4 |

The [receipt](two_openings.json) gives the observers on each side
of those links. The six choices were found by inspecting the schedule.
In the eight intervals put one charge each in order C L C C | C C L C.
Use the two alternating triples of positives C and one lower L on
each side. The two central C occupy k and k+1 sharply. Put each other
charge in the normalized equal sum of positions in its own interval.
Put the upper in the equal sum on 46 and 47, both isolated through B.
All other places are vacant. Combine the three choices with amplitudes
equal to the square roots of the weights.

The eight occupied intervals distinguish the six branches. This
inventory is preserved on A and B. Thus the reported readings do not
depend on the relative phases **between** branches, even for arbitrary
coherent inputs on the two columns. Each charged layout has squared
upper-removal norm two. This and disjoint charged supports preserve
the [sector reflection construction](free_sector.md) without
identifying an input line.

No two charges meet through B. Their order and both signs are exact.
The central ranks have one opportunity apiece to leave their starting
sites in the last row, and one between them in the first two. On the
A-only and two-opportunity rows the A mover has a two-site interval
so it stays out on B if it moved. Each outward movement has
p = .49999627166… from the [exposed positive calculation](first_opening.md).
Both movements use independent intervals. For weight d on the last
row the final opening rate is p + d p(1−p). The double rate is d p².
The [test](test_two_openings.py) exponentiates the two full generators
on all charge words of each branch, recomputing each electric cut.

**Duration control.** Let C, the third appointment, occur on other
copies. The first row has a later central contact. In each other row
only those alternatives still touching undergo the central colour
exchange. This loses 4/9 of their tag probability. The pulled-back
tag effect on the incident alternating triples is diagonal in the
incoming charge layouts. All other turns at C either preserve charge
order among positives or exchange colours within a triple. Thus the
total tag rate after C is

    1 − (4/9) [.3(1−p) + .4(1−p)²] = .8888877…

This is a separate tag check. The price guarantee ends at B.

## 1 · What coherence buys and how close the test comes to the limit

Keep these intervals per column, the rank order, both signs, the
upper and the two sharp central positions. Allow arbitrary phases
and correlations over the six outer addresses and the three branches.
Set .860 as an ideal cap on each mean, leaving room for the .006
allowance and more than .006 returned. The cap is supplied.

| Column | Achieved after B | Upper bound after B |
|---|---:|---:|
| 1 | .62363802 | .62363861 |
| 2 | .61317327 | .61317374 |

These are numerical enclosures for the specified apparatus. The
following calculation proves them without assuming the best launch is
a product.

* For each rank let q and r be the fields just before and after that
  charge, in thirds. The sum of all squares divided by 108 is the sum
  of (q²−r²)(x−k)/108 over charge addresses x by telescoping. Each
  active exchange adds g times the ordinary two-place difference matrix
  within its interval, g=π/4. The full price is a sum of independent
  rank operators. Free A therefore factors as well.
* Write a,b for one rank's contributions at A,B. On the launch domain
  use a and b′ = exp(i a) b exp(−i a), restricted to the sharp starting
  position for the two central ranks **after** this conjugation.
  For a diagonal mixture of the outer positions the mean over A and B
  is at least the sum of the smallest diagonals of (a+b′)/2. This
  exceeds .998 on every branch. Even the best such mixture needs
  extra supply at one of the stops. Recording all six outer addresses
  and ignoring the results would leave the same opening rates and
  spoil the price comparison.
* For a general preparation any convex combination of the two prices
  is bounded above by the cap. Use weights t = .3890972 and .3909354
  on A for columns 1 and 2 respectively. Lower-bound each rank form
  t a + (1−t) b′ by subtracting a proposed scalar and checking every
  leading principal minor is positive. Add the rank bounds on each
  branch. If s is the smaller single-opportunity bound and z is the
  two-opportunity bound, then d ≤ (.860−s)/(z−s). Insert this into
  the opening formula.
* To approach those bounds, use the lowest numerical vector of each
  rank form. Take its first component real positive. Round its real
  and imaginary parts in units of 10⁻⁸ and normalize. Use the product
  of these vectors in each branch. The three weights in millionths
  are (246563,258870,494567) and (267810,279482,452708). The program
  checks the minors, both achieved prices and the rates using ball
  arithmetic at 128 bits. Floating calculations propose only vectors
  and scalar lower bounds. Each receipt entry is within one billionth.

Resolving the last differences would require much finer apparatus
than the finite stores. With .001 additional absolute frequency
uncertainty and .000060 in trace distance, the simpler trial still
opens on over .598 of attempts. The third-visit loss remains visible.
The bounds do not optimize other supports, other schedules or incoming
states without the paid preparation. They establish a short opening
with labelled groups. Long-lived dissociation, permanent constituent
identity and a conserved rest energy remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.two_openings"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_two_openings"
~~~
