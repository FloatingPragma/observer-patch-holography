# How to reconstruct connections without the wiring diagram

Homes 0 and 319 use the [delivered records](../clock_trial.py)
of Unison Spindle and the matching Loom control. The final law
remains open. [Results and conditions](README.md) ·
[Finite algebra](Meters.lean) · [Reader](analyse.py)

## 1 · What is in a record?

The [custodian](collect.py) checks the active copies at both
receivers and gives each bank its own permutations of loops,
contacts and homes. An independent sign choice per loop and
contact hides both conventions. The same names persist within
a bank across settings and preparations. Record numbers line
up the openings and closes of each preparation. A number gives
an order for the comparisons. It supplies no duration.

The first instrument gets a contact transfer \(J\), the mean
\(A\) of its two opening electric readings and its closing
reading \(B\). Separately it gets the loop reading
\(Z=(2R_1-3R_3)/5\) from channels numbered from zero. It sees
no list of which loops touch which contacts. It never uses the
individual load histories or the hand apparatus.

For the unperturbed [meter law](../../unison_loom/law.py),
condition on the preparations, appointments, opening differences
and resulting transfers and stops. A difference drives the
comparison. Its independent Gaussian sum gives the error in
the opening mean. Neither that sum, the closing error nor the
loop error steers these transfers. The opening and closing
variances are each 3. The loop variance is \(39/25\). This
calculation assumes the law's independent detector distributions.
It would need revision for a controller that reads these errors.

## 2a · Which loop terms must be present?

In a block with weights \(w\), use the weighted sum of transfer
less electric increment for \(X\). At an interior boundary take
the mean of the previous close and next opening. For the other
instrument use the weighted sum of \(Z\), again called \(Z\).
Disjoint blocks within a width use disjoint detector errors.
The boundary terms have weight one. Thus

\[
v_x=6+\tfrac32\sum_i(w_{i+1}-w_i)^2,\qquad
v_z=\tfrac{39}{25}\sum_i w_i^2.
\]

For each contact assume \(X=\mu b+\epsilon\), where
\(Z=\mu+\eta\) and at most two entries of \(b\) are nonzero.
The unknown columns of \(\mu\) may vary over all blocks.
The variances above are for \(\epsilon\) and each column of
\(\eta\). All projections are over the \(n\) complete blocks.
Write \(G=Z^T Z\), \(t=Z^T X\).

For a loop \(h\) we have the exact identity

\[
t_h=b_h Z_h^T\mu_h+\sum_{j\ne h}G_{hj} b_j+
 Z_h^T(\epsilon-\sum_{j\ne h}\eta_j b_j).
\]

The first inner product is positive if
\(\|Z_h\|>\sqrt{v_z}(\sqrt n+6)\) and the error norm stays
below that same threshold. The Gaussian norm bound fails with
probability at most \(e^{-18}\), by concentration of the
Euclidean norm about its mean, at most \(\sqrt n\) in noise
units. For the true fixed coefficients, condition on \(Z_h\).
The last term has standard deviation
\(\sqrt{G_{hh}(v_x+v_z\|b_{-h}\|^2)}\).
If the magnitude of the projection exceeds the maximum cost
of the other terms plus the noise allowance, its sign identifies
the coefficient. That rules out a missing term too.

**Two ways to bound the cost.** With gains bounded by 0.4,
multiply the sum of the two largest absolute off-diagonal
entries of the row by 0.4. Use \(2(0.4)^2\) for the upper
bound on the squared norm. Require six standard deviations.

At width four also drop the gain bound. For the true coefficient
vector, \(\|X-Zb\|^2/(v_x+v_z\|b\|^2)\) has a chi-square
law with \(n\) degrees of freedom. Let \(q\) have upper tail
\(10^{-6}\). On each possible pair of loops put

\[
H=G_{\rm pair}-qv_z I,\quad c=H^{-1}t_{\rm pair},\quad
R=qv_x-X^TX+t_{\rm pair}^Tc.
\]

On the event that the residual passes, the true pair satisfies
\((b-c)^T H(b-c)\le R\). Check strict diagonal dominance with
positive diagonal before using this ellipse. For a row \(\rho\)
of \(G\) restricted to the pair with the tested entry zeroed,
the price is at most
\(|\rho c|+\sqrt{R\rho H^{-1}\rho^T}\).
For the norm use \(\|c\|+\sqrt{R/d}\), with \(d\) the smaller
diagonal of \(H\) less the magnitude of the off-diagonal.
When the pair includes \(h\), use the tighter bound
\(|c_j|+\sqrt{R(H^{-1})_{jj}}\) for the remaining entry.
The [calculation](support.py) records both bounds. The tightening
followed inspection of one unresolved term. Both use the same
residual and projection events. Require 5.75 standard deviations
against every surviving pair, including pairs with one or both
coefficients zero.

For two banks and five widths there are 1,620 norm bounds and
777,600 two-sided projections. The extra test uses 155,520
two-sided projections and 960 residuals. The union bound is
less than 0.00391. It covers selection of the two leading
projections and both norm bounds. Only the true coefficients
need to pass their residual test. Reusing the data across
widths requires no independence. This is a risk calculation
for the stated protocol. Earlier inspection of the first panel
makes that application exploratory.

## 2a · Can the connections predict hidden readings?

The [surface reader](surface.py) takes each identified pair
as an edge. Complete every three-clique by a triangle. Check
that each edge belongs to two triangles, that the link at each
vertex is a single cycle and that the graph is connected.
These are assumptions and checks on the inferred triangulation.
The classification of closed surfaces gives a sphere when
the Euler characteristic is two.

Choose signs for the loops so that the two ends of each edge
oppose each other. Around each triangle the three signed
contact readings then cancel every circulation term with a
common coefficient per loop. Match each triangle's transfer sum,
in either orientation, against all anonymous home load changes.
Require a unique bijection. This stage uses the separately
released training changes.

For the [hidden comparison](withheld.py) let \(C\) have
entries equal to the recovered signs times two divided by each
loop's degree, the calibration of the [balance meter](../../unison_loom/balance.py).
Whiten \(X-ZC\) by \(v_x I+v_z C^T C\) at width four.
Apply the two-sided chi-square check at 0.001 per bank.
For the delay control take the previous report's loops.
For a further control shift the anonymous loop names by one
place. Drop the first report of each preparation for all three.

Sum the three oriented closes at a home. Zero initial electric
balance and cancellation of the loop terms predict the change
\(Q\) in load since the opening. The sum \(Y\) has error
standard deviation 3. Against a rival mean \(P\) (zero or
the preceding load change), let \(d=Q-P\). The fitted gain is
\(d^T(Y-P)/(d^Td)\) with standard error \(3/\|d\|\).
Test zero and one within six standard errors. Each home uses
a close once in each contrast. Across 1,280 contrasts a union
bound of 0.00000253 covers the two-sided deviations from the
true means even with shared contacts.

## 2b · From a surface to an apparatus bearing

Enumerate the images of one ordered triangle. Across any edge
the third vertex of the next triangle has just one possible
image. Extend until the map fails or gives a bijection. Check
the edges again. The stabilizers give the remaining uncertainty
after one or two shared corners.

Only at this point give the [hand reader](dials.py) each
home's ordered local contacts, whether the contacts exchanged
hands, the opening differences and the sign readings in the
first report. These orders themselves reveal incidence. They
are reserved for the hand experiment. Test every placement
of the Level 2 [pulse and analyzer design](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py).
A crossing in this report applies the same pulse twice on
the incoming hand. Trace the ordered contacts backwards to
the initial preparation. Compare against a separate
[forward reader](../clock.py) on four archived settlements.

For each sign the amplitude has the form
\(a+b e^{-i\alpha}+c e^{-i\beta}\). The coefficients follow
from the local pulses acting on the fixed triplet axis,
the rest of the triplet and the doublet. The squared modulus
is affine in the cosines and sines of \(\alpha,\beta,\alpha-\beta\).
Fit these six coordinates freely by least squares on the
calibration starts. Select a placement there. This forecasts
the held answers without seeing them.

For a true probability \(p\), fixed forecast \(f\) and
Bernoulli answer \(Y\), the reduction in squared loss is
\(2(Y-p)(f-p)-(f-p)^2\). Hoeffding's lemma bounds the
expectation of the exponential of twice this reduction by
one. Multiply over independent signs conditional on their
settings and calibration. Markov's inequality gives the
threshold \(\log(1000)/2\) for falsely rejecting the true
placement and angles at risk 0.001 per law and bank. This
covers the true setting regardless of how many rivals are
examined. The laws' paired answers and the two forecasts on
the shared panel need no mutual independence.

The [angle reader](angles.py) first minimizes the held loss
over the six free coordinates for every placement. It checks
that all surviving placements have identical responses.
To enclose the angles, subdivide the full torus into boxes.
The tangent of the convex quadratic in the six coordinates
bounds it below. On a box of half-width \(h\) the phase
increments are bounded by \(h,h,2h\). For each sine and
cosine pair, allow half the squared increment times the
gradient norm for the Taylor remainder. Discard boxes only
if the lower bound exceeds the threshold plus \(10^{-7}\).
After 13 subdivisions per axis report the enclosing intervals.
All numerical tests use double precision.

For the alternative with unknown analyzers minimize separately
at every home over both analyzer choices and six unrestricted
coordinates. A placement whose minimum exceeds the same
threshold fails even with that freedom. Placements giving
identical pulse patterns remain indistinguishable when the
analyzer choices are free. The enclosing angle intervals
apply to the common-angle apparatus only.
