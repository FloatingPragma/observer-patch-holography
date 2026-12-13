# Can a moving probe predict when a charged report changes sides?

**Yes, for exchange on the prepared Level 4 path.** The probability of finding
the lower to the left of the probe rises from .187872 to .518431 at two
settings with nearly equal flight speed and absolute spatial pitch. Independent
neutral flights predict both readings. A single constant exchange width
accounts for the entire crossover. The electric term is common to every
alternative here, so this identifies a limitation on interpreting transfer
as a running electric coupling.

[Record](connected_scale.json) · [Flight](connected_scale.py) · [Tests](test_connected_scale.py)

## One charged launch

Use the [200-holder path from 4174 to 175](../rest_reference/step.md)
in release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The record pins the guide and archive as well. Only the wiring and priorities
come from the deposit. These are simulated follow-ups with supplied packets,
a common colour basis, phase controls and an isolated path. Other visits and
face updates are parked.

Put a colour 2 probe and one lower among colour 1 holders. Both colours
read +1 in thirds, the lower −3. Keep the [fixed exterior and 68 held
reports](../rest_reference/step.json). For the lower at index j the path
fields are +2 on links k < j and −2 elsewhere. The test checks the balance
at all 5,120 sites for every j. Every exchange carries its required writes.
The path contribution to the electric price is always 796/108 per count.
Removing this common phase leaves aI + bS on an active contact, with
a = (1−i)/2, b = (1+i)/2 and S the transported swap.

Use the [single-report packets](../rest_reference/passage.md#correcting-for-finite-bandwidth)
with the lower centred at 100, label 1/2, and the probe centred at 46
or 38, label 1/2+d. Restrict the probe to indices below 68 and the lower
to indices at least 80, then normalize each. Apply the [inverse alignment](../calibration/INVARIANT.md#from-the-recorded-priorities-to-alternating-contacts)
before release. The supports remain separate, reaching at most 72 on
the left and at least 76 on the right. This keeps the charged packet
identical for every probe setting, including its electric writes.

Each path observer counts continuing records from release, waits included.
After 83 sweeps of five matched counts, compare the two marked addresses
on each attempt. Record P, the frequency that the lower is now on the left.
The aligned reading includes 11 forward alignment layers in the detector,
outside the 415 flight counts. The raw comparison omits them. No address is
read during flight. Detecting the probe requires resolving its colour
relative to the background.

## Exact prediction from other flights

At ordered addresses x < y decompose the two label assignments into their
normalized sum and difference. When the markers meet, their sum is fixed
and their difference acquires a−b = −i. The first is the contact rule for
two identical upper reports among vacancies. The second is exactly the
determinant a²−b² of the one-marker gate. Away from a meeting each marker
makes its own one-body move. Thus for every matching, including the inverse
preparation and forward detector, the difference evolves by the exterior
square of the one-body evolution. This argument needs equal gate amplitudes
and the common electric price. It needs no infinite-guide limit.

On matched neutral guides propagate the probe and target envelopes separately,
obtaining u and v. Also launch them together as **identical** uppers, obtaining
J on ordered pairs. Write F = u(x)v(y), G = v(x)u(y). The difference channel
is A = F−G, of norm one because u and v are orthogonal. The sum channel is J,
also of norm one. Recombining gives the two ordered charged amplitudes
(J±A)/2, hence

    P = ‖J−A‖²/4 = 1/2 − Re ⟨J,F−G⟩/2.

For each H = F or G use the [two-guide comparison](../rest_reference/passage.md#a-second-detector-that-reads-the-phase).
One arm has the joint launch and an empty guide, the other the two separate
launches. Reversibly route the two sorted reports to the matching order.
Use the uniform reference to calibrate the routing phase for each order,
assuming no address-dependent phase or surviving arm record. Mismatches
stay in the denominator. The two plus-port readings give

    W(H) = [‖J+H‖² + 1 − ‖H‖²]/4,     P predicted = 1/2 − W(F) + W(G).

This uses no charged scattering result. The supplied coherent comparison
is needed only for this independent prediction. The charged reading itself
uses sharp terminal records. Separate propagation alone gives a crossing
rate ‖G‖² above .992 in every trial. Blocking only the colour 2 / lower
swap leaves each neutral reference and each isolated flight unchanged but
forces P = 0, verified at d = 25/24. This is a changed-rule control.

## An independently calibrated scale

On incoming control copies measure the total odd frequency O on aligned
two-site cells. For normalized envelope p this is the sum of
|p(2j)−p(2j+1)|²/2. The lower control gives .997766. For the ideal incoming
modes write h = (1+i)/2 + id, t = (1+i)/2 and w(h) = (h−1−i)/h. Their cell
components are proportional to (1,w). The [ordered contact calculation](../rest_reference/passage.md#deriving-the-collision-term-in-the-action)
gives

    O = 1/(1+2d²),
    M(h,t) = w(t) − (a+b w(h))(b+a w(t)),
    S = −M(h,t)/M(t,h) = (id+1)/(id−1).

S multiplies the reversed outgoing assignment in the sum channel. The
difference channel has coefficient −1 by antisymmetry. On separated
monochromatic branches the transfer is therefore

    |S+1|²/4 = d²/(1+d²) = (1−O)/(1+O).

Half transfer occurs at d = 1, O = 1/3. The probe sweep multiplier
(2d²−i)/(2d²+i) then has negative argument of magnitude 2 atan(1/2)
radians. This is a crossover of an ideal scattering probability.
For finite packets we apply the formula to measured O as an estimate.
The neutral comparison above gives the exact finite prediction.

| d | Probe centre | O | Estimate | Neutral prediction | P | Raw |
|---:|---:|---:|---:|---:|---:|---:|
| .50 | 46 | .666731 | .199954 | .200614 | .200614 | .200590 |
| 1 | 46 | .333003 | .500372 | .498891 | .498891 | .498132 |
| 1.10 | 46 | .292196 | .547753 | .543595 | .543595 | .541148 |
| .48 | 46 | .684682 | .187168 | .187872 | .187872 | .187837 |
| 25/24 | 46 | .315170 | .520716 | .518431 | .518431 | .517178 |
| .96 | 46 | .351328 | .480026 | .479060 | .479060 | .478614 |
| 25/24 | 38 | .315067 | .520835 | .517054 | .517054 | .513746 |

The first three settings were explored first. The last four were held
comparisons on the known rule. No collision rate was fitted. The settings
.96 and 25/24 bracket half transfer in both detectors, including the shifted
launch above the crossover. At 1 the finite reading is just below half.
All packet estimates miss by less than .0042. The inferred width
√[(1−O)(1−P)/(2OP)] lies between .997 and 1.009 throughout.

The cell multiplier K = (1/2−d²−id)/(1/2−d²+id) is conjugated under
d → 1/(2d). The ideal group speed 4d/(1+2d²) links per sweep is unchanged.
The pair .48 and 25/24 tests this ambiguity. For the finite packets measure
z = Σ conjugate(p(x)) p(x+2) using plus and quadrature ports with frequencies
(1+Re z)/2 and (1+Im z)/2. Randomize equally between the two adjacent-cell
pairings, assigning half weight at unmatched ends. The phases are −2.11852
and +2.11717 radians. On separate flights accept index x with probability
x/199. The change in mean times 199/83 gives 1.31081 and 1.30898 links per
sweep. The lower alone drifts by less than .0002 links per sweep. The
transfer contrast exceeds .33 even with nearly matched speeds and absolute
pitches. Resolving the incoming branch matters.

The receipt uses calculated probabilities. At absolute error ε per reading
the neutral prediction moves by at most 2ε and its comparison with P by
3ε. The estimate from O moves by at most 2ε on [0,1]. With ε = .001 the
held sides of half transfer survive. These budgets exclude apparatus and
preparation drift. Numerical agreement of the exact identity is below
10⁻¹².

**OW23 scope.** This isolates a propagating exchange comparison with a
constant interaction width and a scale-dependent transfer probability.
Its charged label can be replaced by another distinguishable colour with
the same exchange gates and an appropriate constant field price. The
comparison cannot identify an electric coupling or tie its onset to the
lightest charged excitation. Those premises remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$m.connected_scale"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_connected_scale"
LDC_ROOT=../large-defect-collider .venv/bin/python -B -W error -m "$m.connected_scale" --mounted
~~~

The final command also checks the mounted wiring and uses the Collider
columns for neutral flights. The charged flight uses the reduced exchange
above. A separate six-holder test checks every input against the registered
sector evolution including the electric phase.
