# Can a single exterior observer read the conserved exchange?

**Yes.** Either holder 2 or 5 can recover both components of the source
using two repeat rates on fresh trials. A different experiment records
a single yes or no per trial that depends only on their conserved sum.

[Calculation](local_price.py) · [Counts](local_price.json) ·
[Native replay](test_local_price.py) · [Two-holder detector](crossing_bit.md) ·
[Spatial profile](../row_23/neutral_stress.md)

## 2a · Two repeats locate the change

Keep the [same stationary inputs and entry 1235](crossing_bit.md)
on Level 202 r13952, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Use 1370901768 or 1370899718 separately. At 0, just before B, the observer
reads its label. After one or two continuing writes it reads again. Use a
new copy for each delay. Write u and v for changes in the probability of
seeing the initial label again. Every first result counts.

    u = c−b,   v = −4c+5b/2,
    c = −(5u+2v)/3,   b = −(8u+2v)/3,   ΔQ = −14u−4v.

The [exact test](local_price.py) pulls each two-read effect back through
v4 and checks all four stationary directions preserving the simultaneous
exterior. The first reading changes the run. These formulas infer the
preparation with that intervention included. Errors at most ε on u,v
cost at most 18ε on ΔQ. The [local balance](../row_23/neutral_stress.md)
then gives the six changes (0,b,b+c,b+c,b,0). On this family the two
observers can infer the same profile without reading the middle pair.

## One deterministic bit on each copy

Write 0 for a vacancy and 1 for a 4. Read every appointment starting at
0. The following two questions have exactly the same yes probability for
every admitted change from the uniform reference.

* **Four records.** Is the string one of 0001, 0010, 0011, 0101, 0111,
  1000, 1010?
* **Five records.** Call the entries a,b,c,d,e in order. If b differs
  from a, ask whether d differs from a. Otherwise ask whether c equals a
  and e differs from a. This question permits either naming of the labels.

In both cases the yes rate is **53/160 + 9 ΔQ/256**. Thus the rate
change times 32π/9 gives the change in mean active exchange price in
radians per count. The rate equals (65 + 54 p)/256 for the
[crossing bit](crossing_bit.md) of rate p. The local bit gives less
contrast per trial. The procedures need no knowledge of the other
holder's clock origin.

Among fixed subsets of appointments 0 through 4 at either indicated
holder, the calculation checks every deterministic binary grouping for
one through four sharp readings. No grouping of at most three has a
nonzero response proportional to Q throughout the matched family. Of
the four-read schedules, 0123, 0124, 0134 allow 260, 32, 8 such groupings
respectively including complements. None is invariant under relabelling.
With five readings there are eight invariant choices. The minimum concerns
this class of one-copy binary questions. The two earlier repeat rates
are separate questions on different copies.

With a supplied random choice, three readings suffice. At 0,1,2 accept
011 or 100 and accept 010 or 101 with probability 1/9. The rate is
7/30 + ΔQ/18. For any fixed pair of appointments in the window, adding Q
to the four outcome effects increases the rank on the matched family.
Even a randomized grouping of that pair therefore cannot do the same job.
If the delay itself can vary, choose one write with probability 7/9 or
two with probability 2/9 before the run. Report whether the label changed.
The two return identities give 1/3 + ΔQ/18 for this lottery. It uses two
readings per copy and two possible schedules.

## Intervention control

Omit the write-2 interrogation on the first branch of the five-record
question. On the second branch omit the write-3 interrogation. Although the
answer ignores these entries, omitting the measurement changes the effect.
The blank stays at 53/160. The [R comparison](crossing_bit.md) changes from
+0.00003433 to **−0.00034714**. A blank calibration alone would miss the
error. The receipt contains independent aggregate binomial samples for both
holders, all seven comparisons and the three procedures, 2³⁸ simulated
trials per panel. The simultaneous 99% Hoeffding allowance on each difference
is 0.000008414 rounded up. A separate replay exponentiates the native
generators and checks every terminal history.

This measures a restricted exchange increment under a supplied clock
schedule. It gives neither a universal clock rate nor a gravitational mass.
[How the profile constrains a ball](profile_area.md).

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.local_price`.
