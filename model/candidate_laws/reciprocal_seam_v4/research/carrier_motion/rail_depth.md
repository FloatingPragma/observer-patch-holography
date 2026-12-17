# Two negative arrivals give a held test of depth

**2a → 2b.** P and Q each distinguish two angular registrations using
the same occupied release. If their filtered electric reading is affine
in material position on C,D,E,H,L,F, the port classes predict the held
F response. The outward registration fails. This fixes a material
distance within that comparison. Adding B to the affine calibration
fails for both registrations.

[Reader](rail_depth.py) · [Extract and results](rail_depth.json) ·
[Tests](test_rail_depth.py) · [Local identities](RailDepth.lean) ·
[Angular calibrations](rail_modes.md) · [Exterior star identity](eleven_chart.md)

## The same one-return release

The input is the particle team's occupied guide, Level 202 radius
3,000, seed 2026120202, release 20261203-electric-seams-v1, manifest
SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47.
The archive supplies the contacts and initial load and charge.
All release and terminal data are simulated follow-ups. The two initial
field references are zero and one additional third along G to H.
The five positive tags are 11111 or 12312. The four settings are
independent samples at P and Q, each of size \(2^{28}\).

In order GABCDEHJKLF start at 02323111110. The letters 0,1,2,3 mean
vacant, positive, occupied neutral and negative, with charges
0,1,0,−3 in thirds. The five matchings are (AJ,DL,BC), (GA,BK,CD),
(AB,DE), (EH), (EF). Make no intermediate measurement. Each edge acts
one time. The net load and charge change on a side of its cut therefore
determines whether unlike visible classes were exchanged. Equal-class
partners would break identity. Both traced negatives avoid such encounters.

There are 496 possible visible end words. Fourteen have both L and F
negative. In each, the first exchange at DL moves the initial D negative
to L. The B negative follows B,C,D,E,E,F. Each end word has a companion
differing only by the last EF exchange. For example 02211011133 pairs
with 02211311130. These are paired outcomes on separate copies of the
same unsteered release. The first word occurs with all the occupied
surroundings shown. No branch is cleared for measurement.

The two negative arrivals occur in 4,157,832 to 4,176,675 samples per
setting and panel. Every calibration and held outcome has more than
258,000 counts on every setting. Frequencies document occurrence.
The test below uses the signed readings attached to each outcome.

## Separate the sorting and test readings

P observes 1597177765 to 1597177786 and Q observes 1597177412 to
1597177456. Stop the material. On the trial and blank, book GA and BC
immediately after field write one and keep four signed electric answers.
This is a terminal readout operation. P uses only write four, Q only
writes three and four, to separate the 324 possible charge patterns.
The least gaps are 51 and 1954 millionths. Use the calibrated signed
columns in the receipt and the three occupancy answers on the first
three zero-charge slots, undoing the known booking, to identify the
full word. P and Q use separate batches. Matching refers to the same
outcome class.

For a pair of words differing by a transfer from X to Y, subtract
their reports and divide by the signed increase at Y. This gives
\(Y-X\) for the unit response, with no contribution from the other
occupants by field linearity in the sharp differences. Use the
registered first-three-write lattices with denominators 18, 162,
1458 to undo millionth rounding before differencing. Independently
the reverse single-transfer pilots in [rail_signals](rail_signals.json)
give the same differences.

| Difference | Test word | Comparator | Increase at destination |
| --- | --- | --- | ---: |
| B−C | 02233111110 | initial | 3 |
| D−C | 02332111110 | initial | 3 |
| E−D | 02321311110 | initial | −4 |
| H−E | 02321131110 | 02321311110 | −4 |
| L−D | 02321111130 | initial | −4 |
| F−E | each of the fourteen | its EF companion | −3 |

The GA booking cancels from every pair. Write \(b=B-C\) for the free
responses. The BC booking adds \(b_{j-1}\) to C and subtracts it from B,
so \(b'_j=b_j-2b_{j-1}\) with \(b_0=0\). Recover b recursively and add
\(b_{j-1}\) to the booked D−C reading. The other contrasts need no
correction. P's first B−C reading is zero.

## A prediction before reading F

Within each panel select two consecutive available writes as in the
table. Set the coefficient of the later write to one and choose the
subtraction of the first so \(D-C=H-E\), the common material
parallelogram on the four core points. Its first residual is nonzero
in each panel, so this determines the filter without L or F.

| Filter | D−C | E−D | H−E | L−D | Held F−E |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(1458(P_3-3P_2)\) | −2 | 6 | −2 | −8 | 8 |
| \(162(Q_2-2Q_1)\) | 0 | 1 | 0 | −1 | 1 |

Put \(\sigma=D+H-2E\). In the [material axes](rail_chart.md) a
transverse in-plane step contributes \(y=-\sigma/2\). DL and EF have
opposite in-plane components \(-\varphi y,\varphi y\), where
\(\varphi=(1+\sqrt5)/2\). Fit the normal contribution z of DL from
\(-\varphi y+z=L-D=\sigma\). The outward chart predicts
\(\varphi y+z=(1-\varphi)\sigma\) for EF, the port classes
\(\varphi y-z=-\sigma\). The latter agrees for all fourteen pairs.
Within this affine comparison the squared LF range is
\(5+4/\sqrt5\), versus \(3+6/\sqrt5\) in the outward chart.

The receipt also checks the measured coordinates with the uncertainty
of [the two angular banks](rail_modes.json). For rows
\(M=(C-D,E-D,L-D)\) of position differences and \(v=F-E\) in
position coordinates, put \(w=vM^{-1}\). Let \(r\) be the three
corresponding scalar differences. The prediction is \(wr\).
If every position has radius \(\rho\), the true slope has norm at most
\(\|M^{-1}r\|/(1-2\sqrt3\rho/s_{\min}(M))\) by the matrix perturbation
bound. The scalar error is at most this times
\(2\rho(1+\|w\|_1)\) by subtracting the two linear equations. The angular
receipt carries failure allowance .001. The class predictions are
\(8.000\pm.082\) and \(1.000\pm.012\). The outward predictions are
\(4.947\pm.213\) and \(.618\pm.030\).

## A change of guide and the limit of the test

Keep the calendar and all detector operations fixed. Suppress only
the AJ exchange in the first matching, making J a spectator. This
has a direct comparison in the full records. A is neutral and J
positive on the first contact. Later material gates omit J. Therefore
a positive at J at the end selects the stay amplitude of AJ. The
[registered generator](../../dynamics.py) factors on this matching
because active edges are disjoint and each electric energy is local.
Conditional on stay, AJ multiplies the remaining experiment by a
nonzero scalar which cancels on normalization. The dormant link has
the initial flux. Thus the shortened guide's end law is exactly the
full law conditioned on J positive. This is a deduction from the
measured guide. No additional simulated sample is counted. The 258
retained words include every calibration and seven held pairs. Both
negative arrivals with J positive occur at least 2,079,280 times in
every sample. Changing the face graph or omitting a calendar layer
would require another argument.

The result has a sharp boundary. Every linear combination of the
free exterior responses obeys \(L-D=2D-C-E\), \(F-E=2E-D-H\) and
\(B+D=2C\) by the star identities. The core calibration itself thus
forces the opposite increments and also
\(B+E-C-D=-\sigma\ne0\). The latter contradicts the next common
parallelogram. The electrical detector selects a local affine
description. An outward chart with a nonlinear field response remains
possible. A signal timing law or an independent physical range is
needed to assign proper separation. The five matchings give order.

## Replay

From the repository root the default replay uses the compact saved
reports. The optional source replay reads the particle team's eight
one-return arrays and calibration files in the adjacent workspace.
The receipt binds the input digests and stores the 34 comparison
words per panel. Counts are in sorted word order.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m "$m.rail_depth" | cmp - "$k/rail_depth.json"
.venv/bin/python -B -W error -m "$m.rail_depth" --source | cmp - "$k/rail_depth.json"
.venv/bin/python -B -W error -m pytest -q --import-mode=importlib -p no:cacheprovider "$k/test_rail_depth.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailDepth.lean")
~~~
