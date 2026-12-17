# Can each end time the motion without the itinerary?

**2a · Independent clocks.** Holders 152 and 153 on the settled Level 2 guide separately infer the four-contact order, the exchange angle coefficient and the signed electric coefficient from local label rates. They read the same four appointments twice. The single-label comparison and the paired phase comparison use disjoint trials. Each recovers which private name means release and which intervals follow.

**2b · Elapsed time.** The calibrated duration intervals intersect at **28.64681 to 28.64827** modular units per local repeat. Both ends find one, two and one repeats between matching events. Divide a displacement by the appropriate interval to quote the average velocity in this clock. Multiply an existing velocity per repeat by .03490612 to .03490790 for its conversion. The same rate misses a third mode by more than .241 radians. The result concerns a selected two-mode algebra on this guide.

[Decoder](axis_clock.py) · [Receipt](axis_clock.json) · [Tests](test_axis_clock.py) · [Finite identities](AxisClock.lean) · [Earlier local inverse](end_history.py) · [Electric comparison](tap_join.py)

## Inputs and domain

Use the [registered](registration.py) Level 2 guide on release **20261203-electric-seams-v1**, seed 2026120113, mounted manifest SHA-256 **1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594**. The archive supplies the five seats and contact structure. All probabilities and samples here are simulated follow-ups. Inputs and their digests appear in the receipt.

* The [calibration rates](end_records.json) use a sharp colour at 152 and lower at 153. The other preparations keep the colour fixed and put the lower in the two alternatives 153 and 290 with equal magnitudes and relative phases \(-i,+i\). Use the initial sharp comparison, the following four local comparisons and the first signed pair. Rate allowance \(10^{-10}\).
* The [histograms](end_sample.json) use independent releases with privately tagged appointments and 25 local stops from each. One set records a single trit, meaning vacancy, colour or lower. The other records both trits of a pair on the same trial. Every setting retains every outcome. The blind reader needs one origin somewhere in the four marks and a horizon of 0 through 23 repeats. It receives no assignment of their times.
* The [electric measurements](tap_join_records.json) are reserved until both material clocks have been read. In this comparison 0 shares a reading with 152, and 153 measures locally. Matching by private mark is supplied.

Assume the line 152, 288, 291, 290, 153 with the same four contacts visited once each in an unknown repeating order. One complete local comparison covers that word. The homogeneous action on each contact is \(\chi E+g(I-S)\), with E the diagonal sum of squared cut fluxes from the two registered charges and S the exchange. This form, the calibrated launch labels, the nonzero positive exchange branch and rotation angles at most \(\pi/2\) on unequal swaps are premises. Neither instrument uses spatial coordinates or elapsed scheduler indices.

## Identify the operation

Number the contacts 0 to 3 from 152. A lower first arriving at 152 in one comparison must cross 3, 2, 1, 0 in that order. At 153 the colour first arrives in comparison four. Its earliest possible comparison is one plus the descents of the contact ranks along the forward path. Missing any required first crossing delays the earliest final crossing by a whole word. Between required crossings no incident exchange of the moving colour is available. The lower evolves unitarily on the remaining seats. Each required exchange takes distinct lower positions to distinct positions with nonzero weights. If P is the probability that the lower leaves 153 at the first repeat, \(P\le g^2\). On the stated angular branch each unequal exchange probability is at least \(4P/\pi^2\), using \(\sin x/x\ge2/\pi\). Even its fourth power exceeds .0016. The opposite end can therefore detect the first available comparison and infers exactly the three descents.

At 153 the first unequal pair sees electric squares 1 and 4. Put \(\lambda^2=g^2+(3\chi/2)^2\), \(\sqrt p=g\sin\lambda/\lambda\) and \(d=2\cos\lambda\sqrt p\). Read p as the sharp departure probability, d as the difference of lower returns on the signed alternatives. At 152 read the lower probabilities \(r,r_-,r_+\). To reach 152 the lower must be at 290 after the first turn. The subsequent successful path multiplies all three entrance probabilities by one common factor, so

\[
 p=r/(r_-+r_+),\qquad d=(r_+-r_-)/(r_++r_-).
\]

Both ends get \(p\simeq .499966446,\ d\simeq .999843647\). Hence \(\lambda=\arccos(d/(2\sqrt p))\) and

\[
 (g,|\chi|)=\frac{\lambda}{\sin\lambda}
 \left(\sqrt p,\frac23\sqrt{1-p-d^2/(4p)}\right).
\]

The first controls leave the electric sign ambiguous. Using the second sharp lower probability rejects the opposite sign by more than .0472 at both ends. Two corrections using the first two sharp rates give \(g\simeq .7853981634,\ \chi\simeq .00925925926\) with radii below \(2.06\,10^{-10}\).

## Error propagation

The initial boxes evaluate the preceding monotone factors at their extremes. The derivative of \(1-p-d^2/(4p)\) in p has constant sign on the measured boxes. Subtract the scalar phases and centre the electric squares 1 through 36 at 18.5. The norm of a generator change is at most \(18.5e\) for parameter radius e in maximum norm. Differentiating each exponential by its time-ordered integral gives first and second directional bounds \(8(18.5)e\) and \([8(18.5)e]^2\) through two repeats. The corresponding probability remainder after the linear term is bounded by \(2[8(18.5)e]^2\). At each correction multiply this plus the observation and numerical allowances by the maximum row sum of the inverse two-rate Jacobian. The Frechet derivative and response evaluations use numerical allowances \(10^{-8}\) and \(10^{-12}\) respectively. These are floating checks conditional on the stated calibration and numerical tolerances.

One repeat has operator uncertainty \(D=74e+10^{-10}\). For a simple spectral line at separation a the projection of the perturbed eigenvector onto its orthogonal complement has norm at most \(D/(a-D)\), by the eigenvector equation. The same quantity bounds its projector change and hence the dephased sharp-release weight. The weight intervals separate the three largest lines. For the first two with eigenvalues \(z_0,z_1\) and weights \(w_0,w_1\), divide the first positive relative phase \(\arg(z_0/z_1)\) by \(\log(w_0/w_1)\). The relative phase error is at most \(4\arcsin(D/2)\). This is the oriented two-mode modular convention of the [endpoint clock](end_history.py). Other logarithm lifts need independent calibration.

## Blind timing and controls

For every candidate origin, compare two consecutive single-trit distributions at each other mark against each possible shift of the origin's list. A false shift at the selected origin misses by more than .0625. Independently form only the 300 paired-trit tables per appointment. The calibrated inverse of those tables gives two real scores for the clock coherence. The reader tests each candidate origin using the ratio to its coherence. It infers the same four shifts. No single trit enters this second inversion.

| Holder | Private codes in inferred order | Duration per repeat | Largest phase allowance |
| --- | --- | --- | --- |
| 152 | 0, 16, 85, 37 | 28.64608 to 28.64900 | .02087 |
| 153 | 0, 26, 71, 45 | 28.64681 to 28.64827 | .02309 |

The probability comparisons use \(2^{21}\) copies per setting. Apply Hoeffding with 1,024 scalar tests and failure probability .01. For each real paired score take the Euclidean norm of its within-setting ranges across the nine exclusive outcomes. Multiply by \(\sqrt{\log(204800)/(2\cdot2^{21})}\). Add the two eigenvector errors, the dual residual and \(48D\) times the absolute score sum before bounding the phase by the two arcsine errors. Thus the stated confidence is conditional on the separate high-precision calibration rates. The shot sample alone has no signed controls and does not achieve the input coefficient precision.

The last single trits at the nonorigin marks were unused in both clock inversions. All eighteen recorded frequencies at repeats 25, 27 and 28 agree with their forecasts within .000488 against allowances below .001709. Renaming every private mark preserves the result. Exchanging the paired histories of two marks breaks agreement. Reversing one late histogram breaks the forecast.

The first electric gap gives four field writes per repeat and predicts both later appointments. The common conversion is 7.16170 to 7.16207 modular units per electric write in this comparison. The generator pairs one electric step with each continuing write. These data test its observable cadence. The field outside the delivered guide could retain that cadence even with the moving labels held. Neither causal depth nor the field trace alone measures material velocity.

~~~sh
d=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.axis_clock" | cmp - "$d/axis_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$d/test_axis_clock.py"
(cd Lean && lake env lean -DwarningAsError=true "../$d/AxisClock.lean")
~~~
