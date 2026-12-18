# How far from observer 0 could the detector homes be?

**A conditional test of a local three-dimensional reading.**
Suppose two angles and a distance place each
home in a growing ball about 0. On L2-6093 we find 89
disjoint groups of three homes. In each group a choice on
one seam can change the same corner reading on two visits.
Under the assumptions below at least one home per group
must lie within **1.86% of the horizon radius** at the
first emission. The other spheres give 78, 80 and 42 groups.

This limit uses the ideal continuous response of Loom.
A separate estimate using the measured strength of the
reports gives lower counts. Neither argument identifies
particular homes as nearby. Neither establishes a horizon
or expansion. The comparison tests the proposed chart.

[Inspect the two visits](PHASE_COPIES.md#two-visits-at-home-24)
· [Assumptions and plan](PHASE_STEP_PLAN.md) · [Clock](PHASE_STEP.md)
· [All groups](phase_radius.json) · [Reader](phase_radius.py)
· [Size test](phase_brightness.py) · [Tests](test_phase_copies.py)

## 2b · The travel budget

Keep the [electric clock assumptions](PHASE_STEP.md#how-an-optical-step-would-change-with-expansion).
Use the same proper period T at all participating homes,
constant positive H and \(R=c/H\). The 97.5% electric
outer set for \(\gamma=HT\) on the tested domain is
[−0.003638,0.002320], rounded out. Use the upper endpoint
0.0023193359375 of the computed cells for the following
one-sided consequences. The probability statement concerns
the calibrated meter, conditional on the tested hypotheses.

1. Home 0 is the centre in this reading. The other homes
   have fixed comoving locations. Use as bearing the normalized
   centroid of the three corner unit directions. Use either
   the round chart or the [rank-three slow band](CARRIER.md).
   Radii can differ. The assignments are supplied and can
   be tested.
2. Give the new allocation to either end of the seam.
   Assume the fresh choice is localized there and reaches
   every holder whose local outcome depends on it. No
   advance information, shortcut or earlier common input
   carries that choice. Indirect paths and waiting are
   allowed.
3. At most two proper periods separate the choice and
   receipt by the end of the next write. For example,
   aligned write intervals with any slots inside them
   imply this. The journals do not establish it. A shared
   measurement later delivered to a home need not have
   taken place there.

Light traverses at most \(D=1-e^{-2\gamma}\) in units of R
at the time of emission. This follows by integrating
\(c/a(\tau)\) and multiplying by the scale factor at
emission. Thus \(D\le0.004628\). If r and s are radii
in horizon units at emission and C bounds the unit chord
of the bearings below, then the separation d satisfies

\[
 d^2\ge (r-s)^2+rs C^2,\qquad
 d\le D \quad\Longrightarrow\quad \min(r,s)\le D/C .
\]

[`inner`](PhaseCopies.lean) proves this implication. If
one allows m periods replace 2 by m. With no upper bound
on the elapsed time only the much weaker horizon bound
survives. H equal to zero calls for distance in light
periods and has no finite de Sitter horizon radius.

## A consequence requiring no trace prediction

On each sphere leave the three choices touching home 0
fixed. For each other seam and each corner, find the
noncentral holder farthest in the worst case over both
ends of the seam and both assignments of direction.
Take the least address within a billionth of the best
chord to resolve symmetric ties reproducibly.
There is always one with chord at least 0.155674 after
subtracting a numerical margin of 0.000001.

If every noncentral home exceeded 2.98% of R at the
opening, every such pair would have an unreachable
holder throughout. On the safe writes the [common
copy implication](PHASE_COPIES.md#2b--why-the-parent-rule-misses-a-detector-effect)
would make the vector of readings insensitive to the
fresh choices. For the [232 repeat comparisons](phase_radius.json)
the log test value is 15.81. Its preceding control gives
−1.46. The full 269 give 31.94. A second draw gives
15.56 and 31.08. This is evidence against that joint
interpretation even allowing waiting inside the two
periods. The logic uses conditional outcome independence
for unreachable signals. A distributed reading can escape
it. The electric and repeated comparisons share records.
Allocating 0.025 to each does not require independence.

## 1 · A stronger implication for a named repeated choice

On each of those writes reverse one actual odd comparison
at a time. Keep all other choices and the loads at the
start of the write fixed. The [replay](phase_radius.py)
gives an integer change n in the net oriented circulation
around a corner. Include the effects of all subsequent
appointments in that write. Keep a seam and corner only
if this change is nonzero on two occasions at least 13
writes apart. Use the first and last such occasions.
Keep a common holder with chord at least 0.25 from both
ends in both charts. Select disjoint triples in order of
decreasing last label and break ties by seam and corner.
This yields a lower bound on how many can be selected.

The [central turn](SHUTTER.md#2a--what-the-loops-and-electric-meters-resolve)
commutes with the other terms. The next two complex trace
means A and B change by the factors
\(\exp(in/9)\) and \(\exp(-in/6)\), respectively. For
nonzero integer n neither factor is one. Under ideal
continuous preparations the traces are nonzero almost
surely. For fixed gains they are real analytic in the
initial contrasts. At zero contrasts all links stay
central and the magnitudes are 3 and 2. The
[zero set argument](SHUTTER.md#does-the-signal-differ-even-in-principle)
also applies after restricting to the legal sign region.
The analytic continuation at zero serves only to prove
nonidentity. The finite set of choices here preserves the
almost-sure conclusion.

It follows conditionally that a signal must reach the
holder from at least one end. With \(C=0.25\) the
bound at emission is 0.018512. The initial radius is
no larger in an expanding chart. [`count`](PhaseCopies.lean)
checks the distinct-home bound from disjointness. Even
using the entire 165 periods to bound subsequent growth
on L2-6093 gives at most 2.72% of R at the last label.
The bound concerns home locations in this interpretation.
It imposes no requirement that reconstructed bulk matter
lie at those same locations.

## 2a · How large a change do the readings support?

The [raw readings](phase_brightness.json) allow a second
argument without the analytic nonzero premise. Keep the
specified rotation law, load records, variance three in
each quadrature and independent noise across distinct
corner addresses and times. Condition on settings and
assignments. Discard duplicate addresses on each side,
retaining the first group in the list. No trace value
enters selection of a group.

Test whether reversing the offer changes the conditional
mean vector by at least 0.1 in Euclidean norm, in the
detector's own units. Its magnitude is at least

\[
 p_n\sqrt{|A|^2+|B|^2},\qquad
 p_n=2\min(|\sin(n/18)|,|\sin(n/12)|).
\]

For m distinct readings, the total squared length of
the observed four-vectors divided by three has a
noncentral chi-square distribution with 4m degrees of
freedom. Each contribution to the noncentrality is at
most 13/3 by unitarity. If the change is below threshold,
this cap tightens to the smaller of 13/3 and
\(0.1^2/(3p_n^2)\). Under at most k large responses
give the k smallest caps their full allowance. This
maximizes the upper tail. Retain the first k whose
upper tail is at least 0.0025, allowing ten comparisons
within 0.025. The [independent check](test_phase_copies.py)
uses the Poisson mixture at the two adjacent counts.

| History | Disjoint groups | Unique first readings | First lower count | Unique last readings | Last lower count |
| --- | ---: | ---: | ---: | ---: | ---: |
| L2-6093 | 89 | 88 | 39 | 87 | 13 |
| L2-7093 | 78 | 73 | 25 | 77 | 19 |
| L2-8093 | 80 | 79 | 26 | 79 | 7 |
| L2-9093 | 42 | 42 | 13 | 40 | 0 |
| Pooled | 289 | 282 | 145 | 283 | 67 |

The pooled bounds use one test on all four histories.
An earlier calculation used the largest floating point
chord even among geometrically tied holders. Roundoff
could then change which groups were disjoint. It gave 284
groups and pooled lower counts of 133 and 58 here. The
explicit address convention above fixes the choice without
looking at detector values. The counts depend on the
selection rule.
A lower count on one visit does not identify any
individual group or prove the same response on the
other visit. The threshold is much smaller than the
noise on one reading. The power calculation bounds
a number of mean responses using many noisy observations.
Combined with the electric allowance by a union bound,
the first pooled count gives at least 145 distinct
home and settlement pairs inside the conditional radius
at opening. Coverage refers to these specified comparisons.
The experiments are retrospective.

**What remains open.** The measurements demand an account
of how the shared response reaches the records. They leave
open whether a corner describes a distributed observation,
whether home clocks share this cadence and how an observer
maps a local comparison to radial distance. Nothing here
forces the scale factor to grow or measures gravity.
