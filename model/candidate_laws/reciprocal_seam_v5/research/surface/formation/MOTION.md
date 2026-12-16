# Can the released lower leave its reference at bounded work?

With a blank field, keeping one lower far from its
reference on a tree costs half a work unit per link.
On the staggered field the additional electric cost stays
at most one sixth for arbitrarily long trips. This requires a
preparation whose electric work grows at least linearly
with range. The same charge sign and the same release
law admit both readings.

[Protocol](GUIDE_PLAN.md) · [Flight and Fourier check](guide.py) ·
[Integer bound](Formation.lean) · [Formation and switches](README.md)

## A bound for the actual readout

Hold the exterior fixed and keep the lower as the only
charge moving among neutral singles. Orient a tree path
outward from the reference. If the lower goes from the
reference to x, the electric reading on each of the d
path links increases by three in that orientation. Off
the path every reading is unchanged. At a blank start
the cost at x is 9d/18. The two endpoint records on
each path link have opposite signs. The path length can
also be inferred from [directed leaf records](../README.md).

For an arbitrary integer starting field f, each path
link contributes

    f² + (f+3)² = 5 + 2(f+1)(f+2) ≥ 5

to the sum of the initial and final squared readings.
Consequently, for the two electric works B and F,

    B + F ≥ 5d/18,        B ≥ 5d/36 − (F−B)/2.

Equality requires only −1 or −2 on every path link
and no contributions elsewhere. For a distribution of
positions on this same exterior, B is the price at the
reference and F the mean at the stop. Apply the inequality
outcome by outcome. The probability of a report at or
beyond R is at most 18(B+F)/(5R). On a blank guide the
stronger bound is 2F/R. The [closed switch account](README.md#what-work-do-the-homes-compare)
adds the primary change to B, then the net work of
activation, all switches and shutdown to obtain F.
These inequalities exclude a nonvanishing probability
at diverging **link** distances with bounded preparation
and net work on this instrument.

The restriction has a graph form. Suppose on a finite
unit graph the electric difference is three times an
integer flow J of one unit from the reference to x.
No other charges change. Then Σ|J| ≥ d by summing
against distance from the reference, which changes by
at most one per edge. Each seam costs at least 5|J|
in the two squared readings. For |J| = 1 use the integer
bound in either orientation. For |J| ≥ 2 complete the
square to obtain 9J²/2. With a blank start the final
sum alone is at least 9d. This is an implication for
such records on any graph. The v5 free release in this
experiment is on trees. Other moving charges, fractional
currents, a changed exterior, a subtracted extensive
background or a different physical ruler require
separate comparisons.

## A control with unbounded preparation work

Take a supplied path of 132 owners, indices 0 to 131.
Label the sites by x = index−66 for path arithmetic.
Owner 66 holds the double, 67 the vacancy and all
others neutral singles. Even links precede odd links.
Choose decreasing ballots on the even sites and
increasing ballots on the odd sites as in [the
construction](guide.py). On each interior vertex this
gives the prescribed two matchings. The birth contact
is in the first matching. Retain both collar outcomes.
Use separate copies to mark the position immediately
after the birth as a control.

On the second guide set successive readings **outward**
from x = 0 (owner 66) to −1, −2, −1, −2 on both sides.
They are recorded in the orientation of increasing
index by reversing the signs to the left. The distances
and motions below refer to these two supplied paths.
The different interior divergence requires different
exterior data. It does not arise by reinterpreting a
blank run.

At even x the electric work equals the reference B.
At odd x it is B+1/6. Thus a preloaded segment of
even length d costs exactly 5d/36 and permits zero
net extra electric work at its far end. The other
side of a two-sided guide also costs work. The initial
132-owner price is 326/18. The free comparison uses a
phase of one sixth of the work, giving the on-site
detuning 1/36 between alternating sites.

## A ballistic limit with this same field pattern

Repeat the two matchings on longer and longer paths
with both boundaries beyond the causal range of the
observation. Use a two-site cell and its Fourier
pitch k. Set g = π/4, h = 1/72, w = √(g²+h²),
c = cos w, b = h sin(w)/w and s = g sin(w)/w.
After removal of a common phase the two matrices
in one round are

    [ c+i b    i s   ]       [ c+i b         i s exp(−ik) ]
    [ i s      c−i b ]       [ i s exp(ik)   c−i b        ].

They have unit determinant. The eigenphases of the
product are ±Ω with

    cos Ω = 1 − 2b² − s²(1+cos k).

Since b and c are nonzero the phases stay separated.
Differentiating a t-round Fourier packet in k gives
the cell-position moment by Parseval. Divide the
derivative by t. Terms from derivatives of the smooth
eigenprojectors and the initial packet vanish in
norm for a fixed, finitely supported launch. The two
leading terms have orthogonal images and squared speed
Ω′². For either birth preparation supported within
cell zero the summed initial Fourier density is one.
Converting the two-site cell to path links therefore
gives

    lim E[x²]/t² = 4 ∫ Ω′(k)² dk/(2π) ≥ 2s⁴ > 0,

where Ω′ = −s² sin k / sin Ω. This proves ballistic
spreading on the prepared family at bounded incremental
field work. It assumes an expanding paid background and
the specified repeating drive. It supplies no limit for
the blank guide. The common phase removed here would
also remove any uniform rest price.

## Measured comparisons

Each interior receiver counts both appointments of each
round from the shared preparation. The endpoints have
one appointment per round and lie outside the possible
motion. At t = 31 the support is inside −62 through
63. A sharp lower report at a site fixes the entire
electric record under the stated exterior. The table
uses the registered simulation means. The last three
columns are work from activation through shutdown,
excluding the initial field and the birth change.

| Field and birth | B | Birth change | Mean absolute distance | E[x²]/t² | Activation | Positive switch sum | Net |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Blank, coherent | 0 | .250000 | 5.51294 | .04610 | 9.42478 | 32.33468 | 2.50647 |
| Blank, marked | 0 | .250000 | 4.21862 | .03352 | 4.71239 | 12.57240 | 1.85931 |
| Staggered, coherent | 18.11111 | .083333 | 30.49564 | 1.13813 | 9.42478 | 13.97203 | .000182 |
| Staggered, marked | 18.11111 | .083333 | 30.48475 | 1.13716 | 4.71239 | 4.71239 | 0 |

The positive sum includes activation and counts only
the positive part of each net switch. The net column
assumes recovery of negative work. The solver compares
every stop with the sum of switch differences and the
last amplitudes with the registered release. For the
staggered arm the independent 128-cell Fourier sum
predicts each position probability to within 2·10⁻¹¹.
At 1, 3, 7, 15 and 31 rounds, 2^36 simulated trials
per setting give maximum frequency error below .000003.
The [frequency rule](../README.md#what-was-observed-in-the-simulations)
gives joint sampling risk at most .00000264 for all
2,640 position frequencies.

The [square test](../README.md#two-limits-on-reconstruction)
limits any interpretation of the inferred link metric
as spatial range. A finite return, a long flight or a
paid electric separation does not determine the rest
energy of a stable three-dimensional excitation.
