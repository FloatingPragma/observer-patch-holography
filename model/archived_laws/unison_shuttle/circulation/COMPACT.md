# Magnetic flux as a phase

**Three separate L2 histories tell receiver 0 the direction of a
turn.** On L2-589347, 593347 and 601347 the calibrated turn passes
and both the zero and reversed turns fail. No individual L1 or L2
history in this comparison can reject a full delay or omission of
the current contribution. That last distinction is visible when an
external analyst combines the L2 starts.

[Plan](COMPACT_PLAN.md) · [Reader](compact.py) · [Measurements](compact.json)
· [Other receivers](test_compact.py) · [Held L3 result](L3.md) · [Local derivative](SLOPE.md)

## 1 · Two readings of the same interaction

Use the actual Shuttle linkage and its [calibrated block turns](../../unison_loom/connection.py).
Keep the [radial orientation](BALL.md) with $C$ the geometric
face by spoke incidence and $s_v$ the sign converting a stored
ring to that orientation. Write $W$ for the loop at the start
of the active write, $m$ for its length and $A,B$ for the
triplet and doublet blocks. Consider the following assignments
in the finite description,

$$
\beta_v=-s_v\arg\det A_v\pmod{2\pi},\qquad
h_v=-\frac{2s_v}{5m_v}
  (2\Im\operatorname{tr} A_v-3\Im\operatorname{tr} B_v).
$$

The loop itself is a variable in the model. The measured complex
traces have independent errors. No decoder reads the loop matrix
or a determinant from the simulator.

The two relations of interest are

$$
E_t-E_{t-1}=f_t+C h_t,\qquad
\beta_{t+1}-\beta_t=-C^\top E_t/3\pmod{2\pi}.
$$

Here $E$ is the native central electric signal with zero opening
reference. A background added for an absolute spatial Gauss
reading would also enter the second relation unless its circulation
vanishes. A gradient can supply such a reference. The first
equation is the [current comparison](SOURCES.md). For the second,
each triplet determinant advances by the exponential of $iE_t/3$
on its link. Taking the oriented product around the ring gives
the phase equation. The total phase vanishes modulo $2\pi$
because every link occurs in both senses. The factor $1/3$
belongs to the turn calibration. It does not measure elapsed
proper time.

### Why a single vacuum gain can fail

The phase $\beta$ and the intensity $h$ are different properties
of a loop. For example with phase zero the identity gives zero
intensity. Taking the triplet equal to either nontrivial scalar
cube root of unity times the identity and the doublet equal to
the identity keeps the phase zero and gives opposite nonzero
intensities. This is an algebraic example in the allowed block
group. It does not assert that a particular opening realizes
either loop.

In the orientation of $W^{-s}$ the doublet trace is a real
number in $[-2,2]$ times $e^{-i\beta/2}$. For the triplet,
extrema of the sum of the three sines at fixed angle sum
$\beta$ require equal cosines. The three angles are equal or
two are equal and the third has the opposite sign. Hence
the extrema $t_-,t_+$ are the minimum and maximum among
$\sin\beta$ and $3\sin((\beta+2k\pi)/3)$ for $k=0,1,2$.
At that phase the possible local range is

$$
\frac4{5m}\,[t_- - 3|\sin(\beta/2)|,\,
             t_+ + 3|\sin(\beta/2)|].
$$

Continuity and connectedness of each fixed-determinant block
give the intervening values. This range concerns one loop in
isolation. Neighboring products and the actual histories impose
further restrictions. Supplying an arbitrary intensity in that
range on every write would leave the magnetic response unexplained.

A restricted approximation can be made quantitative. For the
ideal trace deficit $R=5-\Re\operatorname{tr} A-\Re\operatorname{tr} B$
the principal eigenangles obey $\sum\theta_i^2\le\pi^2 R/2$.
If $R<2/3$, both block angle sums lie inside $(-\pi,\pi)$
by Cauchy–Schwarz. They are $\beta$ and $-\beta$ in this
orientation. Using $|\sin x-x|\le |x|^3/6$ then gives

$$
|h-2\beta/m|\le (\pi^2 R/2)^{3/2}/(5m).
$$

A physical application needs an upper bound on the true deficit
from the noisy traces on the selected loops. No such restriction
is assumed in the comparison below.

## 2a · How to test a phase when the closing meter affects the route

Use the [doublet identity](../../unison_loom/PHASE_STEP.md) in
stored orientation. For measured doublet trace $b_t$ and ideal
signed electric circulation $r_t$ at the end of that write,
$\mathbb E b_{t+1}\,\overline{\mathbb E b_t}\, e^{i r_t/6}$
is real, even if the real heights change sign. This avoids
division by an unknown small trace.

Condition on the opening contrasts and **all nonterminal closing
errors**. They determine the order, contacts and stop. Write $c_t$
for the closing circulation, $o_t$ for the following opening
circulation, $j_t$ for the circulation of current transfers.
Use $c_t$ only in the weight. The scored $o_t$ is independent of
this weight conditional on the route variables. Set $c_0=o_0=0$.

For a tested turn $u$ and weight $w$ compute
$w\Im(b_{t+1}\overline b_t e^{iu/6})$.

| Hypothesis | $u$ | $w$ |
|---|---|---|
| Calibrated | $o_t$ | $\sin(c_t/6)$ |
| Absent | 0 | $\sin(c_t/6)$ |
| Reversed | $-o_t$ | $\sin(c_t/6)$ |
| Delayed | $o_{t-1}$ | $\sin((c_t-c_{t-1})/6)$ |
| Current omitted | $o_t-j_t$ | $j_t$ |

Sum all corners of the same write first. Under the tested
relation conjugate each trace error in its real-mean frame and
reverse the independent opening mean errors together. This
preserves their joint law and negates the whole sum. Disjoint
pairs in one parity have independent symmetric sums $Y$.
The absolute score $|\sum Y|/\sqrt{\sum Y^2}$ has tail at
most $2\exp(-x^2/2)$ at $x$ by conditioning on magnitudes.
The cutoff is 4.767 for 430 comparisons. Shared seams require
no additional independence. The scores concern the phase
equation given the same measured transfers and electric
instrument. They do not simulate a different settling law.

| External sums by starting parity | Calibrated | Absent | Reversed | Delayed | Omitted |
|---|---:|---:|---:|---:|---:|
| Sixteen L1, odd | 1.20 | −5.18 | −7.93 | −1.35 | −3.56 |
| Sixteen L1, even | 1.08 | −5.81 | −8.18 | −1.79 | −3.54 |
| 24 L2, odd | 0.85 | −16.99 | −20.10 | −6.42 | −11.15 |
| 24 L2, even | −0.28 | −17.77 | −20.32 | −5.24 | −9.55 |

The comparison uses [sixteen ordinary L1 histories](fresh/manifest.json),
[24 ordinary L2 histories](../repeat/sample/manifest.json) and
[one earlier L1 example](../rest/ONE.md) outside the sums.
All 41 histories pass the nominal test. Nine L2 histories
individually reject reversal, including the three that exclude
zero. The choice of a test after inspecting other comparisons
is outside its error allowance.

On a [single larger sphere](L3.md), receiver 0 distinguishes
all four alternatives on each parity. The L3 comparison has
its own joint error allowance and shares its current with
the signed transfer test.

## 2b · Which dimension?

The two phase and current identities work on the surface and
in a radial incidence description of a filled ball. The common
readings alone cannot decide between them. Independent timing
across depth, a prediction of the intensity and a physical stress
calibration remain open. A phase relation supplies none of the
missing premises of the [optical prediction](VOLUME.md).
