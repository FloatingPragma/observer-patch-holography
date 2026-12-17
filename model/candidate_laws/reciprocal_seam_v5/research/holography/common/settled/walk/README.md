# Two local readings of the conformal weight

**2a · Monitored release.** Put one neutral signal on an isolated v5
line. A source pair counts the visits on which the signal leaves its
contact to the right, until either end contact detects it. From that
mean K and the right-end probability p alone the two sides recover
their lengths **K/(1−p) and K/p**. A second reading uses the number
of local appointments until a monitored acknowledgement returns. It
checks the total number of signal steps without a global clock.

**2b · Geometry.** This gives the flat conformal kernel on all **84**
triples of the earlier ten-home guide and **35** on an eight-home
extension of neutral fork 204. On the widest centred guide, omitting
the intermediate measurements changes K from 2 to **5/3**. The shorter
three centred comparisons fail to distinguish these two instruments.

[Calculation](survey.py) · [All 119 readings](readings.json) ·
[Bounded archive extension](extend.json) · [Checks](test_survey.py)

## Registrations

Use v5 job 20261216-v5-r13952-02, Level 202, shot zero, seed 2026120202,
[manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Call the contact between seats j and j+1 edge j. Each distance used below
is between **edge midpoints**, in units of one interval between adjacent
contacts. No observer is postulated at a midpoint.

* [Ten homes](../../../../../openwave/baryons/GUIDE.md). The nine ranks
  47,23,21,29,27,25,4,5,43 give successive layers (6,2), (7,1,5),
  (4,8,0), (3). The independent charged return pilot gives both sets of
  end distances, and all seven opening journals give the distances from
  seat 4. This ruler belongs to the isolated line. The original extra
  1–6 contact takes one step against five on the line.
* [Fork 204](../transverse/forks.csv). Add 1600534000 to
  550,729,731,730,777,782,783,780. The middle four are C,A,B,D.
  Ranks 1,3,31,27,28,6,5 give (0,6,3), (1,5), (4,2). All seven
  first-receipt versions increase by exactly one at every step.
  The contact lower bounds therefore match every path distance even
  with outside routes admitted. All 28 World views give equal nonzero
  straight increments. The bounded read took the radius-two comparison
  lists around C and D, 17 rows, and checks overlap with the
  [earlier extraction](../../../../../openwave/world/fork_archive.json).
  The other outgoing edges are held outside the release apparatus.

Use fresh copies with just label 4, all remaining sites vacant, blank
links and fixed exterior. This supplies the survey apparatus. The archive
gives the ordering and ranges. The predictions below use the registered
[release operation](../../../../../SPEC.md#release-and-detection).
They are separate from the original sharp primary shot.

## How to run and read the clock

Choose end edges a,b and interior source edge x. Prepare the marker at
seat x. At the first scheduled x visit require an incoming stock.
The acceptance probability is 1 if x acts before x−1 and 1/2 otherwise.
Keep the failures as a separate outcome. A source visit writes the
input and the selected endpoint. On every active comparison keep sharp
location reports. Stop at the first incoming reading on either end,
before that edge acts. An idle operation need not touch the marker.
No interpolation of the recorded marks is used.

On vacancies and one neutral stock the active two-by-two block has
diagonal (1−i)/2 and off-diagonal (1+i)/2. The code checks the entire
release layer on every incident stock and all idle seats. Conditioned
on any history the chosen endpoint is fair. The next active contact
touching it is the other edge incident on that seat, even across the end
of a list. It is exactly one midpoint away. Thus the observed sequence
is a fair nearest-neighbour walk, regardless of the inactive intervals.
The endpoints of the material line need no continuation because the
trial stops by the time an end edge is reached.

Write u=x−a, v=b−x. Let N count active marker encounters before the
detector, including the initial one. Some side must be reached in at
most b−a steps with probability at least 2 to the power −(b−a), from
every interior location. This gives integrable stopping. The equations
for the exit probability p and the expected number of steps have
successive second differences 0 and −2, respectively. Their boundary
values give

\[
 p=u/(u+v),\qquad \mathbb E N=uv.
\]

A departure from x has probability 1/(2u) to end the trial on the left
before returning and 1/(2v) to end it on the right before returning.
The number of occupied x visits is geometric. Each contributes half
a right-end mark on average. Thus the **local** mean K is

\[
 K=\frac1{1/u+1/v}=\frac{uv}{u+v}
   =\frac{R^2-r^2}{2R},\qquad
 R=(b-a)/2,\qquad r=|x-(a+b)/2|.
\]

The last equality uses a straight diameter. On a general chord the
product of the two distances is still R²−r² for a Euclidean ball,
but the denominator from the walk is the chord length. An independently
known diameter is then required. The observable concerns a source
contact. It does not assign the same weight to both endpoint sites
when their radii differ.

## Acknowledgement on the source's own clock

When the boundary is detected, let the same monitored signal continue.
Read the first answer at x on the subensemble whose steps back were
all toward x. Compare the reports to identify the run. Conditional on
the first exit side and its distance d, this event has probability
2 to the power −d independent of the outward history. Keep failures.
Use side-conditional means with the original side frequencies, or
weight each successful run by 2 to the power d. Taking an uncorrected
mean among successes biases unequal sides.

Let J be the additional appointments at x from the launch to that
matched return. Count every appointment of this pair, including empty
comparisons. In a repeated list the gap between neighbouring gates
and its reverse sum to one period. Any closed walk on the line
uses each adjacent transition equally often in both directions. Its
total count on the source contact is therefore exactly

\[
 2J=N+d,\qquad 2\mathbb E J=\mathbb E N+(1-p)u+pv
                 =\mathbb E N+2K.
\]

Here the mean includes the side correction. The earliest such return
from a given side takes exactly d further appointments and has joint
probability 4 to the power −d per accepted launch. Both distances can
thus be recovered without using the direction-count inversion. The code
solves the first-step equations using actual gaps and the directed
acknowledgement on each schedule, then checks these identities.
Layer indices are used to prove the number of local visits. No layer,
walk step or idle interval is assigned a universal proper duration.

### Radius and translation checks

On the ten-home guide put x=4, the contact 1557804352–1557806464.
The last column is the side-corrected acknowledgement mean.

| a,b | p | E N | K | E J |
|---|---:|---:|---:|---:|
| 3,5 | 1/2 | 1 | 1/2 | 1 |
| 2,6 | 1/2 | 4 | 1 | 3 |
| 1,7 | 1/2 | 9 | 3/2 | 6 |
| 0,6 | 2/3 | 8 | 4/3 | 16/3 |
| 2,8 | 1/3 | 8 | 4/3 | 16/3 |
| 0,8 | 1/2 | 16 | 2 | 10 |

The last radius is a held discrimination between monitoring protocols.
No parameter is fit to its reading. On the fork extension x=4 is B–D.
The measured intervals (2,6), (1,5) and (0,6) give K=1, 3/4 and 4/3.
These releases establish the dependence on the boundaries. Common
physical length, stress normalization, the modular identification
and proper area are additional hypotheses.

## A control that first differs at distance four

Keep input and output questions at x and absorption at the ends, omitting
all intervening position measurements. For one excursion to distance d
let q(d) be the probability of arrival before returning to x, conditional
on departure to that side. The same renewal calculation gives
K=1/(q(u)+q(v)). For d=1,2 the probabilities are 1,1/2. With two
interior scatterers, transmission at d=3 is a geometric sum starting
at 1/4 with ratio 1/4, giving 1/3.

At d=4, between the two detectors there are three scatterers. After
the first transmission the centre acts on two incoming arms with
matrix S, the same two-by-two block above. Reflections from either
neighbour return exactly one period later with the same amplitude
(1−i)/2. A transmitted portion is detected before it can come back.
Hence

\[
 q(4)=\tfrac14\sum_{m\ge0}2^{-m}
       |(S^{m+1})_{21}|^2=3/10.
\]

The squared entries repeat 1/2,1,1/2,0. The fully monitored prediction
is 1/4. Even absolute errors strictly below 1/40 distinguish these
conditional readings. For the centred radius four this changes the
right-mark mean from 2 to 5/3. Every ordered arm on both schedules was
also propagated with exact dyadic probabilities or Gaussian integer
amplitudes. Undetected tails below 10⁻¹² are included as interval
uncertainty. The interpretation therefore depends on what the
intermediate observers actually record.

## Replay

From the repository root with project dependencies installed, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.walk
python3 -B -W error -m "$m.survey"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_survey"
~~~

Use `--mounted` on the first command to verify the bounded extension
directly against the local archive. This reads the selected records
and manifest, without a new scan of the full simulation.
