# Can a localized profile stand still while its own phase turns?

The charged return experiment gives a test for a fixed profile
with a visible mean. It allows a different unknown phase at
each home on every reading. The restriction is that the five
relative amplitudes and the total size at that home stay fixed.
The test needs four consecutive readings in the temporal
reference of the [law](charge.py). The final law remains open.

## 1 · Substrate

Write \(y_i(t)=g_i(t)v_i\), with \(|g_i(t)|=1\). The profile
\(v_i\) can be zero anywhere, arbitrarily localized and complex.
Set \(x_i=Bv_i\) and \(f_i=2Jx_i-v_i\) as in the
[wave calculation](../THEORY.md). Call an edge active if at
least one of the two outer transmissions is nonzero.
Let \(r_i(t)=g_i(t+1)/g_i(t)\).

**A home with a nonzero inner pair has a constant phase ratio.**
Its inner update equates the same two returned entries of
\(f_i\) to \(r_i(t)\) times the same nonzero pair of \(v_i\).
This determines \(r_i(t)\) on every step.

**At a home with a zero inner pair the mean vanishes.**
Both outgoing inner entries must be zero since their return
is invertible. They equal \(2x_i\). All the outer entries
therefore reflect with a minus sign. On an active incident
edge both directions must carry a nonzero transmission.

Take any home with nonzero mean. It has a nonzero inner pair.
**Every incident edge must be active.** On each port the
incoming and outgoing entries sum to \(2x_i\), so at least
one of them is nonzero. If the other endpoint has a
nonzero inner pair its ratio is also constant. Otherwise
both directions are active. Multiplying the two transfer
equations cancels the link phases by reciprocity and gives
a fixed nonzero value of \(r_i(t)r_j(t)\). Again both ratios
are constant.

## 2a · Observer measurements and effective quantum fields

On that active edge take a direction with nonzero transmission.
In the notation of the law the receiver at i has

\[
 g_i(t+1)v_{ij}=z_{ij,t+1}\,g_j(t)f_{ji}.
\]

The ratio of consecutive link phases must equal the fixed
ratio of the two local phase advances. In the reverse direction
the test gives its conjugate. For three consecutive link
measurements \(a,b,c\) this requires

\[
 c\overline b=b\overline a,\qquad ac=b^2 .
\]

Thus a detectable violation at **every edge** rules out
every such profile with a nonzero mean anywhere, including
one with support unknown to the receivers. Different edges
may supply violations at different times for an exclusion
over a longer interval.

There is a stronger test. Each home needs all three edges to
pass if its mean is nonzero. One violation at that home
excludes it, even when either of the other edges is unresolved.
Take the largest lower bound among the three edges at each home.
If the smallest of these maxima is positive, no home can host
a fixed profile with a visible mean. This refinement was made
after examining the individual edge failures.

The [reader](rigid.py) takes the transports connecting four
consecutive echo marks. Each product has error at most
\(2e+e^2\) for complex input error \(e\). Take the smaller
of the two observed defects and subtract twice this bound
and a numerical allowance. Count an edge only for a strictly
positive remainder. Retain all unresolved comparisons.
A freely rotating link at constant angular rate must remain
eligible for this test even if its phase changes at every mark.

## 2b · Emergent consensus universe

This tests all fixed profiles for the specified transport
on the measured links. It allows independent phase choices
but keeps the law's temporal comparison. A different choice
of time dependent reference would also have to transform
that comparison. A separate added source could change the
links. A varying internal shape at fixed power, a moving
packet, a periodic breathing mode, a signal invisible to
the mean and a statistical stationary distribution are
outside the exclusion. No lifetime or particle species
follows from it.
