# Does the area spanned by two signals measure distance?

**A listener can eliminate fixed detector gains. The result depends
on the source preparation.** Three listeners receive two independent
changes after one free comparison. The area spanned by the two
readings at the third listener is twice that at either of the first
two. Even fixing all three readings at the launch contact, the total
work and the number of exchanges leaves a choice that can suppress
the entire first arrival at two listeners. This defeats an inference
of range from these local launch readings alone.

[Addresses, settings and results](record.json) · [Eight extra opening rows](extra.json) ·
[Reader](read.py) · [Independent propagation and controls](test_read.py)

## Use two local standards at each station

Start with the [two closed turns](../README.md) near
[38077–38078, shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0),
release `20261203-electric-seams-v1`, run `level202-r7904`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are simulated follow-ups to the archived opening. Prepare
the same charged cut on every copy. Keep the field parked during
the bookings. Release with zero added magnetic flux. Use outward
electric differences from the same idle preparation, measured
in charge thirds. Count on the participating observers' continuing
records under [c2, c3 and c6](../../../../../../SPEC.md#declared-construction).
The count starts at release for these comparisons. No assumption
of equal physical time per booking enters the readout.

The common observer prefix is 136010. The two numbers in a pilot
column are the individual standards on the two taps. On separate
copies use a single full exchange across either one. It changes
that tap by the listed amount and leaves the other unchanged.
Read before free propagation. Reverse each calibration separately.

| Station | Observer | Taps | Pilot shifts | Return tap |
|---|---:|---|---|---:|
| S | 3643 | 34, 134 | 4, 3 | |
| A | 3510 | 1, 2 | 1, 1 | 2 |
| B | 3513 | 9, 21 | 4, 4 | 21 |
| C | 3620 | 22, 33 | −1, −4 | 22 |

Let F contain two columns of reported changes and J the two pilot
columns reported at the same station. If P is the diagonal matrix of
the two known standards, the calibrated columns are P J⁻¹ F.
This cancels any unknown invertible two-by-two linear detector
response common to pilots and measurements. A repeatable offset
cancels in the differences. A drifting gain or an extra unknown input
outside these taps calls for a separate calibration. Take the absolute
determinant at a listener divided by that at S. This **signal area
ratio** also cancels common invertible mixing of the two trials.
It is dimensionless. It measures no geometric area by definition.

## Three receivers and a prediction

Use one turn a on 38129 and one turn b on 38130 in separate trials.
S reads its own pair at release. All other taps in the table read
zero difference until their first free comparison.

| Station | a | b | Signal area ratio |
|---|---|---|---:|
| S | −3, 3 | 0, 3 | 1 |
| A | 0, −2/39 | −1/12, 1/39 | 1/2106 |
| B | 0, −2/39 | 1/12, −3/52 | 1/2106 |
| C | 2/39, 11/39 | −1/39, 1/39 | 1/1053 |

At A write the two changes as (x,y). At B predict (−x,x+y).
The two inside faces have equal area and equal adjacency to every
outside face. The initial changes on their rims vanish. Induction
under the free update keeps their magnetic changes equal. The
oriented tap differences therefore obey the displayed rule at
**every** free comparison before any reply. The tests check six
comparisons on two algebraic completions. The reader independently
evaluates both listeners at counts one and two.

At C predict (−y, −2x−11y/2) at count one from the two columns.
This prediction applies to any combination of a and b. The ratios
would agree for a model with common propagation loss at equal
assigned range, equal emission into those directions and orthogonal
polarization transport on equally calibrated instruments. They
disagree by a factor of two. The measured time is a free count,
and equal radius and isotropic emission have no independent support.

### Holding the receiver fixed

At A write F₁ and F₂ for the response matrices at the first two
counts on unperturbed copies. The generalized eigenvalues of F₂
relative to F₁ survive unknown fixed source and receiver matrices.
Indeed the product F₂ F₁⁻¹ changes by similarity. Its trace is
817/234, determinant 25573/8424 and discriminant 2591/54756.
Its two eigenvalues are positive and unequal. A common scaled
orthogonal transport between those samples would have equal
eigenvalue magnitudes even for a reflection. Thus a copy of one
envelope with the same attenuation for both components fails this
test. A held calculation at B gives the same invariants. This
says nothing against dispersion, different ray families or different
instrument responses to light.

## One additional turn changes the first reply

The third closed route t on 38125 transposes the endpoints of tap
50, returns them the long way and restores all other labels.
It writes −4 times its oriented incidence column. It touches none
of the four observers. It gives A the first mark (1/9,0) and gives
C (0,0). Thus C's two-turn prediction fails for t. The same three
routes, repeated with opposite orientations allowed, give for turn
numbers (u,v,w)

    S at release, taps 34,36,134 = (−3u,−3v,3u+3v),
    A at one = (−v/12+w/9,(v−2u)/39),
    C at one = ((2u−v)/39,(11u+v)/39).

The three circuit shifts have total squared norm
54(u²+v²)+18uv+96w²+24vw, by counting their shared edges.
Their cross term with the prepared reference is zero. At u=2,
v=4 the settings w=3 and w=−4 have equal work. Add five
exchange-and-undo pairs on the first contact of a to the shorter
preparation. Each now has 100 exchanges, work 2376/36 = 66
in the declared units, and the same launch triple (−6,−12,18).
All owner labels and charges return to their initial values.

| Turns | A at one | A at two if first was blank | C at one | Reply at S from A, B, C |
|---|---|---|---|---|
| 2, 4, 3 | 0, 0 | 7/54, 0 | 0, 2/3 | 3, 3, 2 |
| 2, 4, −4 | −7/9, 0 | | 0, 2/3 | 2, 2, 2 |

Use a as the first column and either of these preparations as
the second. The ratio at A and B changes from zero to 7/6318.
At C it remains 1/1053. These choices are indistinguishable at
the three local launch contacts at release and by the stated
cost. The extra route can be recognized by its other participants.
The first-arrival time and even the rank of the transfer change
without having to move any detector. This is a control on the
source definition, with settings selected after examining the
incidences. It excludes interpreting the first counts or these
determinants alone as a source-independent optical distance.

## Timing and coverage

Use separate sharp relay trials for each listener. A or B replies
at its first reading above 1/78 in either absolute difference in
the first two counts. C only tests count one. For the listed trials
strict errors below 1/78 per difference suffice. A missing trigger
means no detection in the stated window. The reply uses one full
exchange at the listed return tap. On S the first live minus blocked
difference at taps 34,36,134 is (1,−1,0)/117 from A or C, and
four times that from B. It appears one comparison after triggering.
A delay of one moves the reply one count later. A strict error
below 1/234 on the first return difference suffices at the midpoint.
The comparison requires repeated matched copies, subtractable
blanks and a supplied sharp controller. These thresholds concern
the exact mean predictions. Single-shot precision is unproved.

The first difference uses only faces meeting the tap. Faces meeting
A and B and every face adjacent to them have all incident edges
covered by the chart. This suffices through count two. C and the
return at S require just one comparison each. The unknown exterior
in the return cancels against the blocked trial. The second sample
at C is excluded. No exterior value is asserted by the truncation.

## Replay

From the research checkout omit `--full` for offline replay.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.beam.range
d=model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/beam/range
python3 -B -m "$m.read" --verify --full
python3 -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
