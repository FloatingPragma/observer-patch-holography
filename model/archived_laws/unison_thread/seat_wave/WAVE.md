# Testing the entire frequency interval from one survey

[Plan](PLAN.md) · [First six histories](results.json) · [Reader](read.py)
· [Independent test](test_wave.py) · [Conclusions](README.md)

## From measurements to the proposed step

Let C have one row per oriented ring and one column per seam.
The [paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1018)
uses the unweighted incidence, transposed in our notation.
Also test $B=\sqrt W C$ with $W_{ii}=6/m_i$ for ring length $m_i$.
This second choice comes from the [linearized loop step](../seat_depth/README.md).
Take orthonormal columns U at one positive eigenvalue λ of BBᵀ.
For the unweighted test take B=C. The edge projection has columns
$P=B^\top U/\sqrt{\lambda}$. The first two nonconstant bands
have dimensions 3 and 5. Each band is tested separately. Orthogonal
changes of basis within a band preserve all the tests.

On label t the incoming electric signal in this band is $X_t$.
The observed opening $Y_t$ projects the average of the two offers.
Use both endpoint words to verify the gain of the lower address.
Project these gains to obtain $J_t$. For the observed magnetic
impulse take

$$
 I_t=(2\,\Im\operatorname{tr}_3-3\,\Im\operatorname{tr}_2)/5,\qquad
 H_t=-P^\top C^\top W I_t/3
$$

using the two measured imaginary channels. The weighting of the
instrument stays the same when changing the angular projection.
The [balance](../seat_stress/README.md) predicts that
$X_{t+1}-X_t$ equals $J_t$ plus the noiseless part of $H_t$.

If the electric component reads a freely propagating oscillator
after subtracting its linear response to the transfer, its
restoring impulse changes by $-aX_t$ on the next step in this
indexing. Subtracting consecutive electric changes gives

$$
 X_{t+1}+(a-2)X_t+X_{t-1}=g(J_t-J_{t-1}).
$$

At the face step $a=\lambda/9$ and $g=1$. The eigenvalues for
dimensions 3 and 5 are 0.26433 and 0.77151 in the paper geometry,
0.26780 and 0.78319 with ring weights. We also test the entire
closed band $0\le a=4\sin^2(\theta/2)\le4$, including marginal
endpoints, and arbitrary real g. The two free initial amplitudes
per component allow a coherent excitation. The hypothesis is
about this additive response, detector and origin clock. A
general driven quantum measurement process need not obey it.

## Why a single record can distinguish models

The [implementation](../../unison_shuttle/law.py) uses the
difference of two independent normal offer errors for every
decision and turn. The independent sum appears in the measured
opening. The previous closing error can change later priorities.
Neither the opening sum nor loop errors feed back into the
dynamics or consent. Conditional on the signal, transfers, other
inputs to the law and duration, opening errors across the
orthonormal columns are independent with variance 3. This uses
the supplied normal instrument law, ignoring roundoff. The
[tests](test_wave.py) check the separation against every draw
after scoring. Closing errors are excluded as response meters.

At fixed a subtract a particular solution with the measured
drive, and project off the two homogeneous solutions. If g is
free, project off the driven column too. At a correct reading,
squared residual divided by 3 is chi-squared with $(T-2)k$
degrees of freedom for k components, one fewer for free g.
This is a goodness-of-fit check using all openings. For a
future reading see [the separate predictions](PREDICT.md).

For the balance use the first differences of Y, subtract J and
H, and retain the full temporal covariance. The opening
contribution is tridiagonal with diagonal 6 and off-diagonal −3.
The extra independent contribution on each label is
$Q=(39/25)K^\top K$ with $K=W C P/3$. The sine transform in
time and a rotation diagonalizing Q whiten these differences.

## How to exclude a continuum of frequencies

For T labels apply the orthonormal sine transform of type I
to the entire recurrence. Extend the unknown endpoints freely.
The result at frequency j is

$$
 (a-\mu_j)\widehat X_j=g\widehat F_j+u_j b+v_j c,\qquad
 \mu_j=4\sin^2\frac{\pi j}{2(T+1)} .
$$

Here F is the first difference of J, u and v are the transforms
of the first and last coordinate vectors, and b and c are
arbitrary k-vectors. The first and last entries of F are immaterial.
In a closed interval of centre d and half-width r divide each
equation by $|d-\mu_j|+r$. At the true parameter, replacing X
by Y adds an error of norm at most the original opening error
norm, because each multiplier has magnitude at most one.

Project off the scaled u and v columns per component, then the
one common scaled force column. The squared residual divided by
3 is a quadratic in a. Minimize it on the interval including both
endpoints. The minimum over the whole cover cannot exceed the
squared norm of the true opening noise divided by 3 under the
hypothesis. The latter uses Tk degrees of freedom. Only one
interval needs to contain the true parameter. The tail is a
conservative bound. No assumption of independent frequency
trials enters.

We first used 2,048 equal closed intervals. After seeing two
surviving intervals near zero on the earlier start 1892001,
we subdivided **every** surviving interval into 32 equal parts
when at most 128 survived. Both initial and final bounds are
retained. Each refinement is a lower bound on the same full
interval. We kept the original level and credited any surviving
subinterval to the whole parent. This numerical calculation
uses floating point. To check it, [a second implementation](test_wave.py)
uses only time differences. For the interior recurrence matrix
$D_a=D_d+(a-d)P_0$, where $P_0$ selects the interior,

$$
 D_aD_a^\top \preceq
 (1+\eta)D_dD_d^\top+(1+1/\eta)r^2 I .
$$

This follows by completing the square. The inverse of the
right side gives a lower bound for the weighted discrepancy.
That test eliminates g, minimizes the quadratic and bisects
independently with η=0.0004. The four numerical exclusions
survive both calculations, including the [first](test_forecast.py)
and [second](test_sequential.py) reserved groups. There is no
formal interval-arithmetic certificate.

## All first-stage outcomes

Each cell lists the bands excluded at 0.01/144. Both incidence
choices give the same decisions. A dash leaves the reading open.

| L2 start | Face step | Free g | No input | No restoring force | Measured balance | Free a and g |
|---|---|---|---|---|---|---|
| 1892001 | 5 | 5 | 5 | 5 | — | 5 |
| 1892002 | — | — | — | — | — | — |
| 1892003 | — | — | — | — | — | — |
| 1922001 | 3, 5 | — | — | 5 | — | — |
| 1922002 | 5 | 5 | 5 | — | — | — |
| 1922003 | — | — | — | — | — | — |

On 1922002 the five-component weighted test leaves possible
a values only in [0, 0.015625] and [0.033203125, 0.048828125]
under its conservative envelope. The nominal 0.08702 lies
outside. Surviving intervals do not prove a fit. The balance
is tested with independent loop-meter errors. Its survival
does not supply the missing equation for the next loop.
