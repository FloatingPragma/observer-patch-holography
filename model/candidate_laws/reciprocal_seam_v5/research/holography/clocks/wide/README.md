# Do separated receivers resolve three directions?

**2b · Observer perspective and consensus.** Yes for three independent
changes in first-delivery readings. The Level 4 observers can also
transfer a radial estimate between disjoint teams and use it to
predict other observers' comparisons. **A uniformly sampled
three-dimensional volume fails a separate local test.** Doubling
the radius from 11 to 22 versions multiplies the observed count by
3.973. In this range a nearly uniform surface explains the counts much
better. No interpretation as elapsed time or physical curvature enters
the recording of these integers.

[Selection and controls](selection.md) · [Measurements](ranges.py) ·
[Pair scores](results.json) · [Radial comparison](transfer.py) ·
[Transfer results](transfer.json) · [Checks](test_ranges.py)

## The teams and their held measurements

Use the verified v5 [complete first receipts](../small/README.md)
on [Levels 1 through 4](../../../../cloud/receipts/campaign.json),
release 20261216-recorded-seam-v5, job 20261216-v5-r13952-02,
shot 0, seed 2026120113. The [reader](../small/panels.py) checks the
campaign, manifests and archives. Each result file includes the SHA-256
of each run manifest and table archive. Campaign SHA-256
~~~text
444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b
~~~

Each observer starts with its home entry. The comparison is the version
of first receipt from a named origin. Reversed versions agree. This
symmetry follows from the dependency rule. It supplies no calibration of
prompt flight or clock rate. Select 16 separated receivers by repeatedly
maximizing the minimum measured version to those selected. In this set
choose the quartet with greatest minimum separation. Do the same among
the remaining twelve. Use the smallest maximum separation and then labels
to break ties. No angular positions are supplied. Replacing every held
pair reading by one preserves both selections in the tests.

At Level 4 the two teams are A = (64, 727, 3259, 3919) and
B = (288, 902, 3026, 3463). Their internal separations range from
58 to 66 and 54 to 77. The remaining 5,097 observers of the largest
communicating component outside the 16 give **12,987,156** unordered
held pairs. The scores compare each pair's directly recorded version
with predictions from four ranges per endpoint. These are exact finite
censuses on one release. The pairs reuse many readings.

## Three measurable changes

Take four version rows \(T\) with the same origin columns. Remove a
common offset per origin by \(U=HT/2\), where the rows of \(H\) are
\((1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)\). Centre each contrast across
the \(n\) columns. The least singular value divided by \(\sqrt n\)
gives its weakest root mean square change over all unit directions.
On Level 4 it is **21.385 for A and 16.461 for B**. Per-reading errors
bounded by \(e\) can reduce this by at most \(2e\). Centring and \(H/2\)
are contractions, and the input error has Frobenius norm at most
\(2e\sqrt n\). Integer principal minors of the scatter matrix certify
rank three at \(e=10.69\) and \(8.23\) respectively on the fixed panels.
The corresponding numbers of distinct contrast triples are 4,648 and
4,572. The labels retain information beyond these coordinates.

The same test on the held members of each version ball, conditioning on
its measured membership, distinguishes broad spread from local spread.
At radius 11 the median weakest changes are both 1.26. At radius 22
they are 3.42 and 3.32. At radius 22 a one-mark perturbation per
anchor reading preserves three independent changes at 5,039 and
4,738 centres respectively. Rank alone cannot decide between a bent
surface and a volume.

## Forecast from each quartet alone

Give a team its six internal ranges \(D\) and the four ranges \(r\) from
each held observer. In a flat three-dimensional trial double-centre
the squared distance matrix to get the anchors' Gram matrix. With
\(J=I-\mathbf1\mathbf1^\top/4\) the matrix is
\(G=-JD^{\circ2}J/2\). The cross products with each held position are
\(-J(r^{\circ2}-\operatorname{diag}G)/2\). Factor \(G=AA^\top\)
on its three positive directions, solve for each position by least
squares and predict every held distance.

For a round space of inverse radius \(k\) try
\(G_{ij}=\cos(kD_{ij})\). Locate a positive \(k_*\) at which the least
eigenvalue vanishes by bisection between \(0.01/\max D\) and
\(\pi/\max D\). This chooses one branch. The other three eigenvalues
are positive on both teams at every level. A round two-dimensional
surface at \(k_*\) has these unit-vector cross products. Three-dimensional
round spaces at \(k=\sqrt f\,k_*\) use four positive directions for
the tested \(f=1/4,1/2,3/4\). Factor \(G=AA^\top\). Solve
\(Ay=\cos(kr)\) by least squares, normalize \(y\) to unit length
and predict \(k^{-1}\arccos(y_X^\top y_Y)\). These steps are exact on
the respective compatible geometries. The receipt reports normalization
errors and discrepancies on the input panel.

Mean absolute error on the withheld ranges, in local versions, is shown
as A / B. The curved alternatives borrow a distance law. Their scale
comes only from the six team readings.

| Level | Held pairs | Flat 3D | Round 3D, \(f=3/4\) | Round surface |
|---|---:|---:|---:|---:|
| 1 | 2,016 | 1.44 / 1.77 | 0.92 / 0.80 | 1.33 / 0.87 |
| 2 | 45,150 | 2.44 / 3.04 | 1.59 / 1.34 | 2.99 / 2.38 |
| 3 | 795,691 | 6.17 / 5.88 | 2.13 / 1.98 | 3.08 / 2.79 |
| 4 | 12,987,156 | 14.34 / 15.50 | 3.00 / 3.14 | 4.15 / 4.36 |

The pair file uses indices a and b for teams, followed by \(f\),
with 0 for flat and 1 for surface. Each score lists mean absolute
error, root mean square error, number within one and number within
the base radius. The zero prediction gives the mean measured range.
At Level 4 this mean is 47.00. At separations through 11 the surface
has errors of 1.19 / 1.38, close to 1.24 / 1.38 at \(f=3/4\).
The improvement at large separation motivates the following control.

## Does another team supply useful depth?

This follow-up reuses the held pairs. At every interior fraction match
the two unit-vector charts by orthogonal least squares on just the eight
team labels. Each team has a unit pole \(p\) proportional to
\(A^{-1}\mathbf1\). Its four anchors have the same latitude. Decompose a
held unit vector as \(y=z p+\sqrt{1-z^2}\,u\). Preserve the angular
direction \(u\) from this team and replace \(z\) by the projection of
the other team's matched vector onto \(p\). This asks whether an
independently reconstructed radius improves the angular forecast.

At Level 4 and \(f=3/4\), using the anchor latitude throughout gives
errors of 3.75 / 3.97. Transferring the other team's latitude gives
**2.96 / 3.27**. Reversing the transfer list gives 3.87 / 4.06. The
radial estimates correlate only 0.37 / 0.40. They do not agree exactly.

Even an arbitrary fitted common latitude has a sharp test. Let
\(h=1-\cos(kd)\) for each held distance and
\(b=1-u_X^\top u_Y\). Every common latitude predicts \(s b\) with
\(0\le s\le1\). The best mean squared error on the **whole held table**
occurs at \(s_*=\operatorname{clip}_{[0,1]}(\langle b,h\rangle/
\langle b,b\rangle)\). On Level 4 and \(f=3/4\), A's transferred
error is 0.007944 against a best fixed 0.008759. B gives 0.009871
against 0.010782. This advantage fails on both teams at the two
smaller fractions. At \(f=3/4\) it fails for both Level 1 teams,
for B at Level 2 and for A at Level 3.

With fixed charts these two Level 4 advantages tolerate independent
errors strictly below 0.20 / 0.24 in the held distances. For the
calculation let \(\Delta\) be the fixed minimum minus transferred mean
squared error and \(R\) the root mean square difference of the two
predictions. Changing the held comparison by at most \(e\) changes
\(h\) by at most \(\eta=ke\). At another latitude put
\(w=|s-s_*|\sqrt{\langle b,b\rangle}\), using mean products.
Optimality gives an error advantage at least
\(\Delta+w^2-2\eta(R+w)\ge\Delta-2\eta R-\eta^2\).
This tolerance concerns held outputs alone.

A named challenge illustrates the scope. A assigns 159.75 degrees to
(1752, 2348) and 161.24 degrees to (1590, 3490). Any increasing function
of those angles needs at least 9.5 versions of maximum error on the
two readings **92 and 73**. The transferred prediction is 98.57 and
61.89. B also predicts the order, at 94.73 and 77.29, but B's angles
alone give that order. This excludes a rule using A's angles alone
at smaller tolerance. It cannot exclude other bearings, nonuniform
propagation or a different surface. The diagnostic selected the pair
by the predicted reversal, with no reference to its measured result.
The transfer file preserves all teams, fractions and failures.

## Local volume control

Count ordered held pairs through radii \(s,2s\) with \(s\) one eighth
of the 16-station diameter rounded down to at least one. The ratios
are 2.686, 3.272, 3.779 and 3.973. At Level 4 the two counts at
11 and 22 are 817,426 and 3,247,704. Assume uniform sampling within
the tested balls, with unknown common normalization. For a predicted
volume ratio \(q\) the sharp relative count tolerance is
\(|N_{2s}-qN_s|/(N_{2s}+qN_s)\), by matching the two extreme relative
errors. Flat volume requires **33.63%**. Integrating the radial area
factor \(\sin^2(kr)\) in the round three-dimensional trial at
\(f=3/4\) requires 31.27% / 31.24%. Integrating \(\sin(kr)\) on the
round surface instead requires 1.13% / 1.15%. Flat area needs 0.34%.

The measured depth comparison and the sampling test answer different
questions. A varying radius can improve forecasts on a sparsely sampled
or distorted surface. Inferring a filled volume needs a justified
sampling measure. Inferring physical flight or expansion also needs
[clock calibration](../README.md).

## Replay

Run from the repository root with the mounted archives and NumPy.
Synthetic tests use flat space, a round surface and a round ambient space
with either constant or varying radius. The constant-radius control
recovers zero best shell loss.

~~~sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.clocks.wide
python -B -m "$pkg.ranges"
python -B -m "$pkg.transfer"
python -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/clocks/wide
~~~
