# How soon does a field report change?

**2a · Measurements.** Delaying the whole measured loop force by
one active write fails on the larger settlements. The second loop
reading already carries information from outside its incident
seams. Electric measurements also resolve a specific return term
in the calibrated response. These are three distinct questions.

**1 · Preparation and 2b · agreement.** No new intervention. Use
the [eight deliveries](manifest.json) to receivers 0 and 79 or
319, after full settlement. The two receivers verify the same
active records. A step here is one origin write. It includes an
opening comparison, loop readout and closing electric reading.
A reference to an earlier commitment cannot replace these
outcomes. These tests give no sub-write travel time.

[Plan in stages](REPLY_PLAN.md) · [Checks](test_replies.py)
· [Fresh later choices and range](LATE_SIGNAL.md)

## Does the loop kick wait?

Let j be the measured transfer, o the average opening, c the
closing and z the loop reading defined by the
[electric balance](BALANCE.md). Orient a loop in detector order,
call the incidence matrix C and put \(B_{ef}=6C_{ef}/\deg f\).
Let L sum over writes and P shift a sequence by one, inserting
zero at the beginning. In the following formulas \(B\) acts on
the spatial index. Consider the conditional mean relation
\[
 E[o_{2:T+1}-Lj]=-g LB[(1-r)I+rP]E[z_{1:T}].
\]
The fraction r ranges from zero to one and the common gain g
is free. The absent preceding loop is set to zero. This class
does not exhaust possible response kernels.

Take the first 24 writes with a following opening, or the shorter
available prefix. Use the two templates \(c-Lj\) and its delayed
copy. Alternatively use the [calibrated guide](READER.md)
\(-LB z_{\rm predicted}\) and its delayed copy, formed without
the measured loop values or electric averages. Premultiply each
template in time by \((I+LL^T/4)^{-1}\) to get weights W.
The measured o and z are used in both tests. Conditional on
opening differences, transactions and closings, their errors
are independent under the [meter law](law.py). The guide can be
inaccurate without invalidating this independence.

Project the left side readings on W to get a two-vector a. The
projections of \(-LBz,-LBPz\) give the columns of M. Whiten
the electric error using the Gram matrix of W divided by s,
where \(s=1/3\). In the same coordinates let \(Q(y)\) be the
Gram matrix of the weights pulled back onto z, multiplied by
\(13/(25s)\), for \(y=(1-r,r)\). The pullback uses the transpose
of the proposed time shift. At the true g and r,
\[
 (a-gMy)^T(I+g^2Q(y))^{-1}(a-gMy)
\]
has the chi-square law with two degrees of freedom. For fixed
r, diagonalizing Q reduces minimization over g to a quotient of
polynomials of degree at most four. Check every real stationary
point, zero and the limit at infinity.

For a conservative outer interval let \(\rho\) be the larger
maximum eigenvalue of Q at the two endpoints. Convexity of
squared norms gives \(Q(y)\preceq\rho I\). Acceptance at 95%
requires \(\|a-gMy\|^2\le c(1+\rho g^2)\) with
\(c=-2\log(0.05)\). Eliminating g by the discriminant gives
the necessary quadratic inequality
\[
 (a^TMy)^2 \ge (\|a\|^2-c)(\|My\|^2-c\rho).
\]

| Records and weight | 95% outer interval for r | Upper tail at r = 1 |
|---|---|---:|
| L1, closing | 0–0.5820 | 0.00216 |
| L2, closing | 0–0.5251 | 0.00000181 |
| L2, closing, omit 6093 | 0–0.6443 | 0.0000896 |
| L2, closing, full history | 0–0.3883 | \(1.03\times10^{-11}\) |
| L2, calibrated guide | 0–0.0809 | \(9.11\times10^{-270}\) |
| L2, guide, omit 6093 | 0–0.1086 | \(2.47\times10^{-195}\) |

The intervals have separate coverage. The panels overlap. A
fraction of delayed force is not a fraction of a physical
light travel time.

[Calculation](latency.py) · [Bounds and scores](latency.json)

## Can listeners detect a remote opening?

Keep the older corners of the preceding subdivision as listeners,
12 on L1 and 42 on L2. Exclude all seams incident on a listener
from the hidden settings. On the remaining seams conceal either

* the first comparison signs at contacts with even incoming sum, or
* the first magnitude bits in the [folded contrast](FIELD_TAG.md).

Even sums split identically for both signs. Reversing any
collection of the selected signs therefore preserves the whole
load ledger by induction. The sign of an independent centred
Gaussian contrast is uniform given its magnitude. Magnitude bits
in the second test preserve every sign. Divide the selected seams
in edge order into five groups by index modulo five. Keep the
relative bits within each group and hide the five first bits.
Conditional on the other settings the 32 candidate words are
uniform under each construction.

Apply the [prediction from opening settings](field_tag.py) to
each word. Use the measured loop reports on the listeners only.
For each history sum negative squared deviations divided by six.
Under absence of information the assignment ranks are exact as
in the [later test](LATE_SIGNAL.md). The first reports are tied
identically by support. With no loop force the complementary
assignments still coincide at every tested listening corner.
Another reader independently multiplies the rings, calculates
the force and applies the link turn by block diagonalization.
Its scores agree on the second reports. The electric comparison
uses the first closing and the next opening average on just
the seams of those listeners, with each seam counted once.

| Assignment rank among \(32^4\) joint words | L1 | L2 |
|---|---:|---:|
| Signs, opening loops | 1,048,576 | 1,048,576 |
| Signs, through second loops | 615,766 | 259 |
| Folded bits, through second loops | 1,006,145 | 5,621 |
| Signs, first closing | 8,627 | 295 |
| Signs, next opening average | 198 | 610 |
| Signs, both electric readings | 13 | 21 |

On L2 the sign result through the second loop has tail 0.000248
or less. Omitting 6093 gives 70 of 32,768. L1 does not resolve
this comparison. By six writes the L2 loop score selects the
actual words uniquely for both sets of settings. These are
pooled comparisons. A component can influence the first electric
reading on a shared seam before a neighbouring loop responds.
A relay chosen by the observer and a calibrated light return
require more.

[Loop comparison](first_reply.py) · [All assignments](first_reply.json)
· [Independent calculation](seam_reply.py) · [Electric scores](seam_reply.json)

## Which part returns through the same seam?

Test a specific term in the [calibrated prediction](READER.md).
Fix all contrast and load records. Predict the four loop means
at each ring. Call the two complex traces at ring g, write t,
A and D, and put \(z_g=(2\Im A-3\Im D)/5\). The predicted central
electric kick at seam e from f is \(-h B_{ef}z_f\), with
\(h=1/3\). It contributes the commuting turn
\(-h^2 B_{ef}z_f\) on that link. This is the central generator
with eigenvalues \(i/3\) and \(-i/2\) on the two blocks.

For each directed pair of ends \(f,g\) of e remove **just**
this turn from g's next contribution back on e. The angle
to add to g's loop is
\[
 u=h^2 C_{eg}B_{ef}z_f(t-1).
\]
For the delay comparison substitute \(z_f(t-1)-z_f(t-2)\),
starting at t = 2 and setting \(z_f(0)=0\). The corresponding
change at g is
\[
 \delta z_g=\frac25\Im[A(e^{iu/3}-1)]
           -\frac35\Im[D(e^{-iu/2}-1)] .
\]
The [matrix check](test_replies.py) multiplies actual predicted
links by the inverse central turn and recalculates the traces.

Sum \(hB_{eg}\delta z_g\) over both directions and accumulate
from write 2. The result X is the predicted full electric
reading minus the altered prediction. All other inputs and
later loop histories remain fixed. This isolates a contribution
to a measured response. The test changes the reader and holds
the driving history fixed. In particular changing only one
outgoing term can change the charge balance. Repeat in the
circulation subspace by removing the orthogonal projection of
X on the rows of the home divergence matrix. This comparison
preserves the divergence constraint.

The average Y of the closing and the next opening average has
independent errors of variance \(1/(2s)\). Write P for the full
electric forecast. Against the family \(P-(1-b)X\), estimate
\(b=1+\langle X,Y-P\rangle/\|X\|^2\). Its standard error is
\(1/(\sqrt{2s}\|X\|)\). Use the same 24-write window as for
latency, with 46,080 paired readings on L2.

| Comparison on L2 | Retained b | Standard error | Deviations from b = 0 |
|---|---:|---:|---:|
| Omit, all | 0.992 | 0.078 | 12.73 |
| Omit, circulation | 0.983 | 0.088 | 11.14 |
| Delay, all | 0.892 | 0.157 | 5.67 |
| Delay, circulation | 0.711 | 0.211 | 3.36 |

For omission in circulation the closing alone gives 8.44
standard deviations, the next opening alone 7.31. Omitting
6093 leaves 8.27 for the pair. The delay comparison weakens
to 2.42 without 6093. These numbers assume the full forecast
of everything outside the selected term.

### Can measured loops supply the turn?

Use the same selected orientations, now calculating the change
from measured traces. For noisy angle \(\hat u\) and either
signed frequency \(p=1/3,-1/2\), substitute
\[
 \exp(ip\hat u+p^2 V/2),\qquad
 V=(h^2 B_{ef})^2 n (13/25)/s ,
\]
where n counts the one or two earlier observations in the angle.
This is unbiased by the Gaussian characteristic function. The
current trace uses an independent error. The comparison weights
still come from the drive forecast and the known calibration.
Let \(W=V_0^{-1}X\), with \(V_0\) the error covariance of
\(Y-L(j-hBz_{\rm obs})\). It is \(I/(2s)\) plus the propagated
loop error \((13/25)h^2(LL^T\otimes BB^T)/s\) in time-first
order. Measure the compensated change in the same projection
\(\langle W,\widehat X\rangle/\langle W,X\rangle\).

**Error bound.** Put \(a=h^2|B_{ef}|\), \(v=(13/25)/s\),
\(w=|h B_{eg}(L^TW)_{te}|\), and use n = 1 for omission and
2 for delay as upper bounds. Sum over directed seams at each
write. For \((k,c)=(3,2/5),(2,3/5)\) let
\(J=\sum_{k,c}\sum_{t,g}(\sum_f wc\,2.4na/k)^2/s\).
This bounds the variance from current detector noise times
the mean exponential difference, since \(|z|\le2.4\).
The centred exponential difference times that same noise
contributes at most
\[
 M=\sum_{k,c,t,g,f}(wc)^2(\exp(nva^2/k^2)-1)/s .
\]
Distinct incoming neighbours use independent earlier errors.
Products with centred current noise have zero conditional mean
given earlier errors, so their variances add through time.

For the part with true current means, the bounds \(|A|\le3\),
\(|D|\le2\) give a Lipschitz constant per earlier z of
\(P=a(0.4 e^{nva^2/18}+0.6 e^{nva^2/8})\). Replacing each
independent earlier error in turn gives the variance bound
\(K=n^2v\sum_{t,f}(\sum_g wP)^2\).
Indeed half the expected squared change from an independent
replacement bounds the corresponding variance contribution.
The two possible shifted lists of coefficients add in Euclidean
norm. Mixed products are orthogonal to all the single-time
terms in the omission case. For delay, a mixed product uses the
current error as well as past errors. A later mean term can
involve two of those times but uses only one ring's errors.
The mixed term uses two **distinct** rings, so the covariance
is still zero. A bound for the numerator variance is therefore
\((\sqrt J+\sqrt K)^2+M\).

In circulation the measured projections on L2 are **1.007**
for omission and **0.965** for delay with respective standard
deviation bounds 0.077 and 0.172. They support a nonzero
turn correction under the stated instrument assumptions.
The stronger test substitutes measured loops for the entire
balance and the correction at once. It gives discrepancies
0.745 and 0.742 in these units for the two altered readings,
with standard deviation bounds 0.336 and 0.534 by adding loop
error bounds in quadrature only where independent. These are
nonlinear statistics. Variance bounds alone do not give a
95% exclusion for those discrepancies. The high significance
in the table needs the calibrated prediction.

[Phase and covariance calculation](return_turn.py)
· [All projections and controls](return_turn.json)
· [Which event would be a second light echo?](ECHO_BUDGET.md)
