# What five exterior observers can identify from one signed seam each

A receiver on a fresh replica can resolve both currents passively by opening one previously closed seam. The same receiver distinguishes that wiring change and measures an identical independently launched pilot across all nine current pairs on either fixed circuit. [One-seam experiment and exact receiver records](FACE_PROBE.md)

The six source owners and five exterior stations use the enrolled seams and oriented
windings of the [two-birth survey](../../row_26/instrumented_survey/README.md).
The measurement is the difference of the marked and blank readings at each station's
booked seam, in thirds of the electric unit. The input is one positive winding at
each of the five launch stations in separate preparations. A booking labels a pair
of records in this circuit. Elapsed time requires the station's hand.

## Experiment and falsifiers

1. Use appointments 0 through 21 of the intact aperture to infer a common recurrence
   for the 25 signed responses. Reserve appointments 22 through 36 for prediction.
   A single incorrect signed reading rejects the recurrence. Test its all-appointment
   extension against the enrolled face update independently of the held readings.
2. Between the winding and reception, omit one of the 17 face updates, with the
   same face omitted at every appointment. Include the intact control. Use all five
   receivers through booking 12 to distinguish these 18 preparations. Keep any
   indistinguishable faces in the same class. Compare each calculated record with
   the Collider reader on the corresponding aperture.
3. Give each enrolled face its own real multiplier on the return from face
   circulation to the seams. A unit multiplier is the native circuit and zero
   parks that face. Determine the rank of the derivative of the finite measured
   responses at the native circuit. A deficient rank leaves perturbations
   unresolved to first order. This calibration assumes fixed launches, read heads,
   booking sequence and gains on both arms of the background subtraction.

The aperture tests concern the propagation and observability of a signed winding.
The benchmark asks whether the same source changes measured light bearings, clock
ratios or round-trip delays. A change of measurement apparatus carries its own
intervention label.

## What the station records determine

The five stations distinguish every pair of the 18 shutter settings. Of the 153
pairwise distinctions, 75 first appear at booking 1, 62 at booking 2, 14 at
booking 4 and two at booking 6. With all five launches available, each of the
first four receivers can distinguish the entire set on its own by booking 12.
Using all five receivers jointly, the smallest maximum separation of any two templates through booking 12 is
$1035901/1162261467$ in units of $e/3$. An absolute error below half that
separation in every *subtracted* reading preserves nearest-template identification.
[Complete comparison](tomography.json)

The same records answer a stronger question. Suppose any subset of the 17 faces
changes its gain during a source switch, with one constant real gain per face.
The first eight readings on the five-by-five circuit determine all 17 gains
uniquely for the measured panels. The ordinary and held source preparations
give gain one on every face. A separately acquired
change of curl step from $1/3$ to $1/2$ gives $9/4$ on every face in this
parameterization. For a common step $h$ and multiplier $w_i$ on face $i$,
the measured coefficient is $9h^2w_i$. Multiplying $h$ by $c>0$ and dividing
every $w_i$ by $c^2$ preserves the records. The two recovered settings predict 725 withheld readings
each at bookings 8 through 36. Thus **every nontrivial static change of these face gains
is excluded by the exact ordinary records**, even allowing compensating
changes on other faces. Quantitative bounds for noisy simultaneous gain
estimates require their own conditioning analysis. [Exact inversion](face_gains.py)

Uniqueness depends on the preparation. If all faces are parked, allowing
only face 13 to respond gives identical observations at every booking.
None of the five launch windings drives that face directly. Exact inversion
therefore has an explicit ambiguity away from the measured panels.

Write $D$ for the oriented seam-by-face incidence matrix and $K=D^T D$.
The launch exchanges produce the columns of $DB$, with $B$ equal to $-3$
times the five selected face vectors. Each receiver reads one row of $D$,
giving the five-row matrix $H$. For diagonal face gains $W$, the face
coordinates after one booking are $(I-WK/9)B$. At successive bookings they
obey $q_{t+1}=(2I-WK/9)q_t-q_{t-1}$. These identities follow by eliminating
the face circulation from the two native kicks with zero tagged initial
circulation. The observed outputs are $Hq_t$. The triangular coefficients
of these polynomials convert the measured prefix into moments $H(WK)^k B$.

Five same-station readings identify the five wound faces. Lower-order
cross-station and same-station moments then identify nine adjacent face
gains by exact linear systems. Four moments from one receiver at orders
4 through 7 determine the three remaining faces. The reduced polynomial
basis consists of each unknown minus its recovered value, proving uniqueness
without an initial guess or proximity assumption for these data. The solver
also checks every unused channel through booking 7. A 17-by-17 derivative
minor at unit gain has determinant $-334731302496$ in the moment coordinates.
[Moments, minors and withheld predictions](tomography.py)

Across all five launched faces the early intact moments also give a minimal
common polynomial of degree 17. Its coefficients predict every one of the
375 held readings through booking 36. Substitution in the enrolled matrix
annihilates the launch vectors, so the recurrence extends to every booking
on this fixed schedule. The prediction uses no late read head to fit a
coefficient. The 17-dimensional statement concerns visible face moments;
the aperture can hide a material current on a seam outside the active faces.
[Source-local relay and remote current measurement](SOURCE.md)

Two outside observers can also test propagation with finite local clock and
detector resolution. On a separate spherical-dust source, timed angular
echoes predict a held bearing and a two-radius frequency ratio. The five
Reciprocal Seam stations have no calibrated angular ring for that inference.
[Local clock and detector test](CLOCK.md) · [Angular radar and the source of its geometry](ANGULAR_RADAR.md)

## Reproduce the measurements

From the OPH root, install the model test requirements. For the native acquisition
use the [Collider source](https://github.com/muellerberndt/large-defect-collider/tree/1fe8ebffd533269d62452c7ec92f0a6fc13eb150)
at commit `1fe8ebffd533269d62452c7ec92f0a6fc13eb150`. The reader verifies both
the WebAssembly binary and the electric reader. The Python analyses can read
the deposited signed records directly. Before grouping the 2,112 sharp repair
outcomes into nine current pairs, the replay verifies every initial seam reading
on all 85 seams. It also checks each positive winding and its inverse on all
528 distinct stock exits.

```sh
package=model.candidate_laws.reciprocal_seam.openwave.row_27.optical_transfer
python -m "$package.native" --verify --collider /path/to/large-defect-collider
python -m "$package.tomography"
python -m "$package.source_decoder" --verify
python -m "$package.receiver_clock" --verify
python -m "$package.angular_radar"
python -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_27/optical_transfer
```
