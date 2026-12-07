# What do two observers learn as new repairs arrive?

Two separately enrolled Level 202 receivers each recover **16 signed repair bits across eight writing events** while the earlier electric signals continue ringing. Neither receiver needs the launch schedule, a blank copy of the experiment or the other receiver's observations. This is a way for their independently readable histories to grow. The number of messages at a fixed time and the number recoverable through repeated writing are different physical questions. [Source outcomes, local records and controls](stream.json)

## Find a law for what the receiver will hear next

Observer 0 and its beacon read their own private seam after each free electric comparison. Use the previous [two-writer calibration](../central_capacity/README.md), the two mounted cuts of release 20261203-electric-seams-v1 and the same three enrolled faces. Write once at one end and let the field evolve. For a local increment trace $y_j$ use the centred second difference $Dy_j=2y_j-y_{j-1}-y_{j+1}$. At appointments 4, 12 and 24 one receiver can solve for three coefficients from its readings. The resulting recurrence is
$$
D^3 y-2D^2 y+\frac{106}{81}D y-\frac{68}{243}y=0.
$$
The three equations are independent. The recurrence predicts 108 held one-step comparisons across the second receiver and a previously unused sign/location at both taps. Withdrawing a face produces a residual above 0.00355 in the free-increment units. Withholding the initial write from a blank field leaves the readers quiet. [Calibration and held traces](readings.json)

The symmetric functions of the three recovered mode values give a dimensionless ratio $53/162$, enclosed in 0.32624–0.32808 allowing an absolute error of $10^{-8}$ on each calibration increment. The corresponding ratio for the first three nonconstant scalar multipoles of a round sphere is $27/100$ at every radius, from $2,6,12$ times a common scale. A synthetic spherical spectrum returns that ratio in the same estimator. The test compares the eigenvalues of the finite-step wave operator $D$, with its known discrete dispersion. It excludes identifying all three recorded modes with those first three multipoles by a change of units. The physical origin of the measured modes is independently checkable: $9D$ has eigenvalues $6,6-\sqrt{2},6+\sqrt{2}$ on this open chain of three faces. They do not select a cosmological radius. [Native propagation and error bounds](measure.py)

## Keep writing while the receivers listen

Two fresh independent strict repair preparations supply the writer choices at each paired appointment. A vacancy and double produce signed transfers 0 and −3 with probability one half each after summing the two orthogonal collar outcomes. In a commissioned read-and-write protocol a separate writer uses its own outcome to choose which way to wind its stock round its end face. The two writers share appointments. No appointment list goes to the receivers. Each round restores all writer stocks while the field retains the earlier waves. The choice of when to write, the transducer and the supply of new preparations are apparatus inputs. These are simulated interventions on archived wiring.

Applying the measured polynomial above to seven consecutive local increments cancels every freely ringing history on this component. On an undisturbed interval the result is zero. A new pair of writes gives first magnitude two; the next increment distinguishes the remote writer's sign. For either receiver the smallest separation between two word signatures is $2/27$ in maximum norm. The exactly calibrated filter amplifies per-increment error $10^{-8}$ to at most $449/1215000000$. A receiver therefore decodes both signs without knowing its initial free phase. It needs six free services before the first launch and at least eight services between paired writes. The absolute error bound is part of the detector specification. Coefficient drift would add an error proportional to the observed signal magnitude and needs separate calibration.

The replay tests all four word signatures, an initially ringing field, nonuniform gaps, extreme signed measurement errors, a shifted writing schedule and a ringing control with no new writes. Both receivers recover the same sequence from their own records. By linearity and the separation bound the decoder is a left inverse for every sequence obeying this protocol. At $m$ allocated paired events there are $4^m$ distinguishable sequences. This is a temporal communication result with new preparations and retained receiver records. The single-launch packing bound and its resource budget apply to the earlier experiment. Neither protocol establishes the area, proper time, duration or lifetime writing budget of a physical vacuum horizon. [Executable protocol](stream.py) · [Lean error bound, scale cancellation and message count](LocalRecords.lean)

From the repository root use Python with SymPy and NumPy. The mounted check uses the observations directory specified in the run guide.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.local_spectrum
python -B -m "$m.measure"
python -B -m "$m.stream"
~~~
