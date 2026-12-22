# A three-dimensional local reading and a failed area calibration

**The same seven comparisons give a full finite register and a
three-parameter family one home can distinguish.** If distances
are assigned by Fisher information in the four exterior outcomes,
only one ball size at most can use the unchanged inside register
at any one entropy per unit area. This is a restriction on that
particular identification.

[Records and controls](README.md) · [Numerical checks](eight.json)
· [Independent volume integration](test_geometry.py)
· [Spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

## The stock that an actual comparison fills

Use the two groups of four seats at close 5. The agreed report
is the seat occupied by the double. Equivalently, retain the full
three load comparison words on that write at each of the eight
homes. These have eight distinct joint values in the [complete
panel](eight_view/manifest.json). The inside words alone have
five values. One leaves four exterior possibilities open. Each
other value leaves just one. This count needs the specified inputs
and slots. It does not count analog meters or later histories.

There are seven independent offer directions and exactly three
choices on the occupied branch. The [comparison proof](SeatOrder.lean)
and the [independent check](test_eight.py) give 16 of 128 settings
per seat. Thus every seat has probability $1/8$ under fresh fair
offers. Counting all seven offer winners as the **joint** report
while keeping the inside words gives multiplicities 64 and four
times 16. It adds $\ln 16$ to the openness and leaves its slope
unchanged. Enlarging the inside report too requires a new count.

Write $p$ for the chance of going inside and $q=1-p$. Give the
inside seats weights $p/4$ each. Outside, use positive conditional
weights $w_i$ summing to one. The inside probabilities are
$(q,p/4,p/4,p/4,p/4)$. In nats,

$$
 S=-q\ln q-p\ln(p/4),\qquad K=q\ln4,\qquad
 S+K=\ln8-D_{\rm KL}((p,q)\Vert(1/2,1/2)).
$$

This discharges `prop:finite-record-bound` **including saturation**
at the native fair preparation. At $p=1/2$, $dS/dp=\ln4=-dK/dp$.
The proposition concerns the probabilities, not equality of
empirical counts. In particular 129 inside versus 127 outside is
compatible with a full register.

These are experimental mixture coordinates. One can draw a mask
from the completed table by assigning probability $p/64$ to each
inside setting and $qw_i/16$ to each setting for exterior seat i.
The map from mask to outcome is already fixed by the splits.
Equivalently bias the three branching choices along a path by the
corresponding conditional masses. Varying these weights is supplied
by the laboratory. The 128 arms establish the conditional outcomes
by running Thread. The continuous family below follows analytically.
Ordinary Thread on these inputs supplies the fair point. The
records do not show a native observer controlling all the weights.

## Which directions a local clock resolves

For a fixed exterior seat choose the sixteen settings with equal
weight. At a given active label form the distribution of the
local ordered partners, words and signs up to that label, with
an earlier stop kept as a shorter string. The four distributions
form the columns of a matrix M. Its rank minus one counts how
many changes of a normalized mixture can be distinguished.
At the uniform mixture, restricting
$M^\top\operatorname{diag}(1/\sum_i M_{\cdot i}) M$ to the
zero-sum plane gives the information relative to seeing the seat.
The [reader](eight.py) uses exact ranks and reports the eigenvalues
numerically.

| Detector on the fixed panel | Active labels | Independent changes |
|---|---|---|
| 294 | 5 then 6 | 2 then 3 |
| 295 | 5, 6, 12, 36 | 0, 1, 2, 3 |

The [fresh controls](refresh.json) retain 294's entire distinction.
Its compressed report on 6 is exactly a no-result symbol or one of
the four exterior seats. No later records are needed. Each label
is on that observer's own modular reference. This growth in the
number of distinguishable changes does not measure an increase in
physical volume.

For [213's question](second.py) let $a$ be the probability that
294 precedes 221 when the double stayed at 294. The four conditional
output probabilities are

$$
 (a w_{294}, w_{213}, (1-a)w_{294}+w_{300}, w_{221}).
$$

The linear map has determinant a up to sign. At any fixed positive
a the distribution can be inverted. The normalized Fisher eigenvalues
at equal weights are $1,1,a/(2-a)$. Only the direction exchanging
294 and 300 loses information. The measured estimate $13/36$ gives
$13/59$ in that direction. A conditional exact binomial interval
at 95% is 0.208 to 0.538 for a assuming independent fresh draws
at this same preparation. Unknown or variable a can confound the
mixture. The secondary reading is retrospective. It does not give
a common ruler simply by having the same rank.

## The conditional metric

At fixed q, the no-result probability at 294 is p and the other
four probabilities are $qw_i$. Assign length L per square root
of Fisher information on this reading. The line element is

$$
 d\ell^2=L^2 q\sum_i\frac{dw_i^2}{w_i}
        =4L^2 q\sum_i dx_i^2,\qquad x_i=\sqrt{w_i},\quad \sum_i x_i^2=1 .
$$

This gives a round three-dimensional region in the positive orthant
of a three-sphere, with radius $R=2L\sqrt q$. Its centre for this
survey is the equal mixture $x_i=1/2$. A full angular ball about
it fits for $0<\chi<\pi/6$. Its area and volume are

$$
 A=4\pi R^2\sin^2\chi,\qquad
 V=2\pi R^3 B,\qquad B=\chi-\sin\chi\cos\chi .
$$

The paper's `prop:ruler` uses a different detector, an optimized
directional question. Here the same form follows from a categorical
likelihood, with a factor of two in radius. The statistical direction
is a change of probabilities. We have no identification with the
rank-three slow spatial band, a freely moving particle's position,
an optical range or the angles seen by a physical observer.

## Can this area pay the measured entropy slope?

Vary p near $1/2$ with fixed L. At each reference size separately,
let the rim move to keep that ball's volume constant. Differentiating
the measured family's metric gives $4q\sin^2\chi\,d\chi=3B\,dp$ and

$$
 \left.\frac{dA}{dp}\right|_V=-16\pi L^2\Phi(\chi),\qquad
 \Phi(\chi)=\sin^2\chi-\frac32 B\cot\chi .
$$

A two-sided saturated bound on $S+\eta A$ at fixed volume would
imply zero first variation by `thm:record-stationarity` and
[`saturated_ceiling_on_fixed_volume_path`](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean).
The independently computed entropy slope therefore requires
$\eta L^2=\ln4/(16\pi\Phi(\chi))$.

| Reference angle | Fixed-volume area slope in $L^2$ | Required $\eta L^2$ |
|---:|---:|---:|
| 0.2 | −0.016024 | 86.5140 |
| 0.4 | −0.253500 | 5.4686 |

The contradiction is exact. Multiply $\Phi'$ by $\sin^2\chi$ to
get $3B/2-\sin^3\chi\cos\chi$. It starts at zero and its derivative
is $4\sin^4\chi>0$. So $\Phi$ increases strictly from zero. No
choice of a common L, common positive gain or volume-only offset
can balance both slopes. Holding the angle fixed instead gives
$-16\pi L^2\sin^2\chi$, a different variation.

The paper's `prop:full-surface` uses a receiver whose flag depends
on the boundary being surveyed. Reusing the same seat question at
every radius loses this dependence. The next measurement would
need to select which records cross each rim using independently
calibrated signals, and to test how the completion counts change
with that selection. Defining the acceptance probability from
the desired area would supply the missing relation. The result
here neither establishes a physical area nor excludes other
registers on Thread.
