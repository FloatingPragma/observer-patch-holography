# Holding one end of the release

**Two launches have equal pressure, equal mean action and equal local scores. After two sweeps with one end held, restoring the original guide changes the total score by +1/8 on one and −5/32 on the other.** Observers 290 and 481 can already tell the launches apart after three counts by comparing colours.

[Experiment](mechanical_wall.py) · [Readings in units of 1/192](mechanical_wall.json) · [Independent checks](test_mechanical_wall.py) · [Stationary action](stationary_action.md) · [Pressure balance](stress_balance.md)

## 1 · Which comparisons change

Use Level 4 seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Number 288–291–290–481–483–480 from zero. Keep the same exterior and equal-charge colours. Each sweep is two continuing records on the active guide, including waits.

* On the [six-holder guide](six_radii.md) A serves 12,34 then B serves 01,23,45.
* On the [five-holder guide](shared_relays.md) hold 288 as a spectator. A stays the same and the second matching serves 23,45. Supply the switch between releases and preserve the spectator colour coherently. The comparison at the spectator is matched by the trial label and stop instruction. It requires no assumption about the duration of a wait.

The tests recover both schedules from the registered priorities. The electric term is a common phase within each release. With T the registered turn on 01, the colour transfers for one live and one held sweep obey F = T G. No continuous length parameter is added.

## 2a · A pressure comparison

Use fresh, unprobed trials stationary through A and B separately on the live guide. The [one-visit result](one_visit.md) gives three odds o,m,i according to pair distance 1,2,3 on the ring 0,1,3,5,4,2. This follows because squaring the two matchings gives the two generating reflections. The sweep-mean longitudinal pressure per holder is o.

After one sweep read the six colours in one common basis drawn uniformly from the four [specified bases](one_visit.py). Give the six sites signs + − − + + −. For each colour square the sum of the signs at the sites reporting it, then add the three squares. Call the live mean R. In the held arm also score the same answers with the first two signs exchanged and average the two scores to get H.

    o = (3H − R − 6)/6.

Indeed the probability of equal answers on a pair is (1−p)/2 for its odd rate p. Expanding the squares gives 3 minus the sum of the signed pair odds. The two sign lists on a live trial give 3+6o−6m+3i and 3+2o+2m−i. The averaged detector commutes with the swap on 01 and hence with T. H is therefore the average of these expressions on either release. Errors at most ε per mean give pressure error at most 2ε/3. A sharp marker at 288 violates stationarity and gives 1/6 from this formula against the live end rate 1/2.

This identity holds on all 729 colour words under the stationarity hypothesis. It checks the calibration using terminal records. Averaging removes sensitivity to the very last turn. A response to the change of release needs a later comparison.

## 2a · The first distinguishing pair record

Compare two supplied launches.

* **E** is the [even inner](six_radii.py) marker. Choose uniformly among mirror pairs 05,14,23 and put a colour 2 in equal positive superposition on that pair among five of colour 1.
* **D** mixes the [three-marker launch](one_visit.json) with probability 1/3 and 111111 with probability 2/3. Discard the mixture label.

Both are separately stationary through A and B. The exact checks give o=m=1/6 and i=0. Thus each has Q=7/3, mean integrated colour phase π/3 per sweep, R=3 and H=10/3. Their regional first derivatives on the [same score instruments](six_radii.md) agree. After the first held sweep, the four pair odds on 04,05,14,15 become 1/12 on both. All other odds stay fixed.

For a stronger control apply the same uniform random colour rotation to all six sites on each trial and discard the rotation label. This optional preparation makes **all instantaneous two-site colour laws** identical between E and D through count two and indefinitely on the live guide. Indeed collective rotations commute with every turn. Averaging a pair over the unitary group gives the uniform mixtures on its symmetric and antisymmetric subspaces with weights 1−p and p, since these subspaces are inequivalent irreducible representations. Every reported comparison here uses only pair odds in expectation and survives that averaging. Without the rotation the input colour populations can distinguish the arms. The claim concerns fresh terminal readings, excluding earlier invasive measurements.

At count three, after one held sweep then A, ask only 290 and 481 to compare their colours in a common random basis. Their match probabilities are **23/48 for E and 43/96 for D**. The 1/32 gap survives absolute errors strictly below 1/64 on each probability. With the end live the probability stays 1/2 for both.

## 2a · Restore the same score

Hold for one or two sweeps, then restore the six-site A-origin score on the output, using the [three-stop comparison](test_three_stops.py) on fresh copies. At additional counts 0,1,3 of the restored guide read adjacent odds by colour matches. Write d=p01+p45 and b=p12+p34 at the indicated additional count.

    Q = 2d(0)+b(0)+d(1)+2p23(1)+b(3)+2d(3).

| Launch | Live Q | Change after one held sweep | Change after two |
|---|---:|---:|---:|
| Dephased | 8/3 | 0 | 0 |
| Outer | 7/2 | 0 | −5/48 |
| Middle | 3 | 0 | 1/6 |
| Inner | 3 | 0 | −1/8 |
| E | 7/3 | 0 | 1/8 |
| D | 7/3 | 0 | −5/32 |

Each score costs at most 32ε for absolute error ε per match probability, hence each change costs at most 64ε. Both opposite signs resolve for ε below 1/512 with exact preparation. The tests also compute the E and D changes directly by dyadic arithmetic on the prepared columns.

## 2b · Limit for gravity

This excludes a prediction of the finite restored score change from the unperturbed pair laws alone, even with the stationary action, local scores and pressure provided. The switch probes a finite change of which comparisons take place. Its physical displacement, support work and duration remain uncalibrated. There is no inference here that a quasistatic metric derivative fails, or that the score change is energy in physical units. The [stress and area comparison](angular_area.md) still needs a physical variation on the same source.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.mechanical_wall"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_mechanical_wall"
~~~
