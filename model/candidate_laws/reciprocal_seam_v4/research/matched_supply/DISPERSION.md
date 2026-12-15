# Which premise lets R infer the rest price from motion?

## The two readings

Use two identical A contacts and a central B. The [paid release](SUPPLY.md)
has contact gain g > 0. Let a and b be the remaining A and B tip
increments, both nonnegative. They enter with opposite signs in the
occupied guide. Write

    M(d) = [[g, −g], [−g, g+d]].

For an equal input on A the two bridges to B cancel. R measures
the smaller eigenvalue m of M(a) relative to a parked lower. The
upper eigenvalue is h = 2g+a−m. Thus

    mh = ga,       0 ≤ m < g,       a = m(2g−m)/(g−m).

For an opposed input on A the bridge amplitudes add with normalized
coefficient k > 0. Reversing the sign on the B tip gives the block

    H = [[M(a), kI], [kI, −M(b)]].

A change of the common bridge sign can be absorbed in B. Let E
be the smaller positive eigenvalue of H. The [phase comparison](RECORDS.md)
resolves E when the low line is isolated with the stated contrast.
When both costs vanish it resolves a pair of lines at ±k.

For every a,b the block has no zero eigenvalue. If H(u,v) = 0,
the two equations give u†M(a)u + v†M(b)v = 0. Both forms are
nonnegative, so both diagonal terms annihilate their arguments.
The off-diagonal equations then give u = v = 0. By continuous
deformation from a = b = 0 there are two eigenvalues of each sign.
For E > 0 eliminate v. The resulting operator on u is

    M(a) + k²(EI + M(b))⁻¹.

Its second term is positive definite, hence E > m. R measures the
increment δ = E−m. The balanced inference is

    m_motion = (k²−δ²)/(2δ).

It agrees with m precisely if E² = m²+k². This tests the finite
dispersion at a measured coupling. It assigns no physical momentum
or laboratory speed to k.

## A necessary and sufficient condition

When a = b the two contact matrices share eigenvectors and the
square of H has diagonal blocks M(a)²+k²I. The positive lines
are √(m²+k²) and √(h²+k²).

Write P(x) = det(xI−H). The scalar off-diagonal blocks permit the
two by two determinant of (xI−M(a))(xI+M(b))−k²I. This follows by
a Schur complement where the first factor is invertible, then by
polynomial equality everywhere. Multiplication gives

    P(x) = (x²−2g²−k²)((x−g−a)(x+g+b)−g²−k²)
           −g²(2g+a)(2g+b).

Set p = x²−m²−k². Subtract the balanced polynomial and use mh = ga.

    C(x) = (x−m)(m²−2g²) + p(x−g−a),
    P(x) = p(x²−h²−k²) + (b−a) C(x).

At x = √(m²+k²) the first term vanishes. The coefficient C(x)
is strictly negative because x > m and m < g. Thus the balanced
prediction is an eigenvalue only if b = a. [Lean](Reading.lean)
checks the determinant expansion after the block reduction, the
factorization, the cancellation with an inverse witness and the
inverse formula below.

Increasing b subtracts a positive multiple of the projector on the
B tip. The ordered eigenvalues cannot increase by the variational
principle. Since equality to the balanced root was excluded for
b ≠ a, raising b above a strictly lowers E relative to that root.
Lowering b below a strictly raises E. The inferred price decreases
strictly with δ. Thus b > a gives m_motion > m and b < a gives
m_motion < m. In particular a = 0 and b > 0 gives a positive
inferred price even with a zero uniform line.

## Predicting the other contact

Given R's two lines, reconstruct a and h from m and the independent
neutral calibration. Evaluate at x = E. If the measured interval
for C(E) excludes zero, B must find

    b = a − p(E²−h²−k²)/C(E).

The [inverse](remote_plan.py) uses rational interval arithmetic on
the supplied binary interval endpoints and rounds its output
outwards. It rejects a denominator containing zero. An interval
straddling zero for b leaves small prices unresolved. The
[eleven comparisons](RECORDS.md) test the prediction with a
separate hold at B.

The argument requires common contact gain, identical A contacts,
the mirrored sign on B, the scalar calibrated bridge and a common
storage convention. A guide-dependent offset on every lower can
violate the inference. The [donor control](../open_guide/READINGS.md)
measures such a surcharge. An offset common to storage and release
cancels from all these comparisons.
