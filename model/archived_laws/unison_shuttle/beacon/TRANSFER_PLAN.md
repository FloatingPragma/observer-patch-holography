# Which loop reading predicts the electric change at a separate edge?

## 1 · Sources and targets

Use the four pinned [L3 surveys](../transit/README.md) in order
717002, 818010, 919006, 1020040. Receiver 0 reads each completed
delivery at seal. Receiver 1279 supplies the cross-check. Each
origin counts $\pi/(6\log 3)$ per active reference write. Use
the aligned labels. Earlier electric and loop comparisons on
these histories are known. Freeze this plan before scoring.

Let $f_t$ be the vector of lower-home gains at write $t$, including
pair removals. Write $A_{ev}$ for signed incidence of edge $e$
in the stored ring of corner $v$. Use $B_{ev}=2A_{ev}/m_v$ with
ring length $m_v$ and $c_t=A^\top f_t$. For $2\le t\le T-2$
set $M_{te}=1$ if **neither home of edge e** touches a nonzero gain
on any of $t-1,t,t+1$. Use all those targets. Count those with
$|(B c_t)_e|>10^{-12}$ separately. Every directly contributing
transfer has different endpoints from the target.

## 2a · Two measurements

Use the average $Y_j$ of the opening offers and
$H_j=Y_{j+1}-Y_j-f_j$. At a target $f_{t+1}=f_t=0$.
Write $X_j$ for the two complex loop reports at all corners,
$z(X)=(2\Im X_3-3\Im X_2)/5$, and
$U(d)X=(e^{id/9}X_3,e^{-id/6}X_2)$ corner by corner.

The [central turn](../transit/PHASE.md) makes $U(-c_t)X_{t+1}$
an estimate of the trace with that write's current removed,
holding everything through its incoming field fixed. This is
an algebraic comparison at the observed contact sequence.
The [electric balance](../circulation/SOURCES.md) asks whether
the next kick uses that trace or the actual trace.

Set $w^0_t=-M_t Bc_t\,512/(512+t)$, with the mask acting
componentwise. The taper favours the [early higher average
slope](../circulation/L3.md). Smooth the contrast to reduce
opening noise at consecutive differences,

$$
w_t=M_t\sum_{r=-4}^{4}2^{-|r|} w^0_{t+r}.
$$

Extend both weights by zero outside the tested labels. The
same weights enter every test. Report $\sum_t w_t^\top(-Bc_t)$
as the normalization for a linear response gain. It need not
equal the number of sources.

For a proposed adjustment $d_t$ form the signed residual

$$
D(d)=\sum_t w_t^\top[H_{t+1}+Bz(U(d_t)X_{t+1})].
$$

| Comparison | Adjustment |
|---|---|
| actual | $0$ |
| absent | $-c_t$ |
| reverse | $-2c_t$ |
| early | $c_{t+1}-c_t$ |
| late | $c_{t-1}-c_t$ |

Also test **same** using $H_t$ and unrotated $X_t$ in the
same formula. This checks the earlier balance with the same
spatial contrast. Finally report **effect**, the conditional
estimate $D(-c_t)-D(0)$ of the signed electric response to
these transfers through this kick. Its sign is actual electric
change minus that predicted with the current removed.

### Uncertainty

Condition on the opening differences and steering errors.
They fix the contacts, stop, transfer history, weights and
rotations. The opening means and the reported loop channels
retain independent Gaussian detector errors of variance 3
per real component in the specified instrument. They do not
steer appointments. Combine all coefficients of any reused
measurement before squaring. Each of the six residuals has
variance

$$
3\sum_t\|w_t-w_{t-1}\|^2+
(39/25)\sum_t\|B^\top w_t\|^2.
$$

For **effect** the openings cancel. With $b_t=B^\top w_t$,
its variance is

$$
3\sum_{t,v} b_{tv}^2
\left[\tfrac4{25}|e^{-ic_{tv}/9}-1|^2+
\tfrac9{25}|e^{ic_{tv}/6}-1|^2\right].
$$

Give each of seven two-sided comparisons per history a
normal critical value $\Phi^{-1}(1-0.01/56)$, allowing 1%
across the four histories in this plan. Compare each to zero
and retain all scores. A zero variance and zero contrast are
uninformative.

## 2b · Scope

A failed adjustment rules out using that rotated trace in
this electric equation on these targets. Such a failure alone
does not show that a transfer caused the trace. The separate
turn calibration supplies that implication. Holding the earlier
history fixed, the current on write $t$ changes the next trace,
then the next kick at the target, read at opening $t+2$.
Later scheduling and subsequent gains remain free. The test
conditions on all actual gains. It is neither a randomized
isolation of one moving source nor a test of the full response
to changing a fair bit. Different endpoint addresses do not
give a physical distance, a light speed, a clock alignment
or a radar return.
