# How does the weighed charge answer a push?

**An independent neutral reading converts the measured
inverse curvature to .39233 through .39307 radians per
count.** This agrees with the [conditional work of the
launch](CONTACT.md). A slower charged comparison gives the
same fitted rest term and .69688 through .69937 from
inertia. An energy comparison by itself misses the change.

The [decisions](IMPULSE.md) use the distinction between
angular frequency and inverse curvature tested on the
[registered charged preparation](https://github.com/FloatingPragma/observer-patch-holography/blob/1f77fe8bd8b7b1277031a8bfda6b4b3328de1083/model/candidate_laws/reciprocal_seam_v4/openwave/row_30/shared_ruler.md).
This test concerns the separate four-seat guide.

## The measured response

Use L's recorded success and a fresh blank. Measure after
disconnecting L. At the start of the free interval impose
a phase θ on every oriented step of one axis and its
opposite on the reverse step. The four-site periodic
guide permits a phase around the whole ring. This is a
changed comparison during flight. The controller supplies
the phase and any work to apply it.

At a stated count collect the uniform output coherently
on each of the four seats. Terminal collection selects
that output. It does not enter the launch. The zero-pitch
block stays separate under the applied phases. At release
its density difference is s a vv†, where Mv = sv, s is
+1 for addition and −1 for removal and a is measured by
the difference of the v counts with the same sign.
Indeed the source couples to v alone at this pitch. The
other three ports stay in their respective full or empty
occupations in the ideal preparation. The [finite
preparation](../turning_scale/LAW.md#how-does-the-occupied-guide-start)
and its opposite-pitch terms are retained in the replay.
At admission above .9999, the block error below 5 × 10⁻¹²
changes a conditional density by less than 10⁻¹⁰. In the
formula A ± xx†/p the three inputs change by at most
the preparation norm each and ‖x‖ ≤ 1.

On this output write m for the unknown positive rest
term, u for the charged spatial coefficient, r = 1−cos θ
and A for the chosen axial matrix. The [simulator](impulse.py)
uses the seven routed comparisons. The reader assumes

    F = mM + u(rB + sin θ A),      F² = (m² + 2ru²)I = E²I.

At fixed θ the normalized current is J = sin θ B + cos θ A.
This is the derivative of the oriented hopping divided
by u. Read it by choosing one seat uniformly in each
of its two sign subspaces on fresh trials. Twice the
difference gives the trace against J. Use joint launch
and terminal rates divided by the launch frequency.
Subtract the blank, take half the difference between
opposite θ and divide by a sin θ. Call this T(t).

Expanding the exponential with F² = E²I gives

    T(t) = K (1−cos(2Et)),       K = mu/E².

In detail, v†Jv vanishes. The commutator term is even
under θ reversal since the M contribution vanishes
and r cos θ − sin² θ = −r. Finally FJF = 2u sin θ F − E²J
and v†Fv = sm. The signed difference cancels s on both
banks. This gives a test of the amplitude as well as of
the oscillation frequency.

## Inferring inertia and speed separately

At each of π/8 and π/3 use the [double-angle identities](Balance.lean)

    cos(2Et) = T(2t)/(2T(t)) − 1,
    K = 2T(2)²/(4T(2)−T(4)).

On the specified short branch 0 < E < π/2, the first
pair of counts must put E below π/4. Use the second pair
for precision and require overlap. Reject an unresolved
divisor or angle. The slope of E² against 2r gives u².
The intercept gives m². Require the predicted K at both
angles to overlap the amplitude inversion
from the same current records. These checks are correlated.

Along an axis E′(0) = 0 and E″(0) = u²/m. With the phase
increment as momentum and the same count unit as the
energy, the inverse curvature is m/u². Separately send a
neutral single on the uniform input. At π/3 its one-count
probability on the opposite cap subspace is sin² c, where
c is the small-angle neutral speed. Its cap term vanishes
and 2r = 1. Use 0 < c < π/2 to recover c from that rate.
The inertia comparison multiplies the measured inverse
curvature by this c². It assumes the same phase gradient
and clock units on both preparations.

| Charged spatial rule | Fitted m | Inverse curvature | Overlap with L's work |
| --- | ---: | ---: | --- |
| Matched | .39260 to .39279 | 2.544 to 2.549 | All twelve |
| Reduced to three quarters | .39258 to .39282 | 4.519 to 4.535 | None from inertia |

Both settings begin with the identical launch. Each fitted
m agrees with its cost. The inertia comparison fails on
the reduced setting because the independently measured
neutral speed is unchanged. Its reading lies between
.39268 and .39272 across the trials.

## What do pushes on multiple axes test?

For the [reserved angles and delays](IMPULSE.md) use only
the first-axis fit of that bank and line. The predicted
signed change on the opposite cap subspace divided by a is

    u²d² sin²(tE)/E²,
    E² = m² + u²d²,
    d² = 2(Σ rᵢ + Σᵢ<ⱼ rᵢrⱼ).

The spatial term flips M and has squared norm u²d² on
every unit input. This gives the formula directly. Propagate
the [marginal intervals](CLOCK.md#why-ten-lines) through
each operation, bounding the variation of sin²(tE) by t
times the half width of E. Each setting passes all 80
comparisons. Dropping the mixed products misses 80 on
the matched and 76 on the reduced setting.

These are responses to twists on a finite periodic array.
They give an inertia under a specified momentum convention
and a current response after an intervention.
They leave open the correspondence with free spatial
motion, the force exerted by a physical controller and a
conversion to laboratory mass.
