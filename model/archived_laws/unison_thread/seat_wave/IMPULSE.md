# Which response can hidden linear modes supply?

**The work has the predicted sign. The responses fail
additivity and reciprocity for finite changes.** In 66
comparisons the two changes to the measured transfers
add exactly. The later field responses add in all 34
cases where their circulations touch separate rings.
They fail to add in all 32 cases with a shared ring.

[Plan](IMPULSE_PLAN.md) · [Compact readings](impulses.npz)
· [All six preparations](impulse.json) · [Proof](Impulse.lean)
· [Checks](test_impulse.py) · [Action](POTENTIAL.md)
· [Ordinary histories](MIX.md)

## 1 · A named intervention

Use 160 of the [completed L2-1552002 histories](../seat_diamond/README.md),
including every baseline and every one- and two-swap case
of the six representative masks in the census. The mask sets
the three offer preferences on write 3. Compare only within
a mask. On write 4 exchange the two offers at the listed
contacts. Measure the changes across all 480 gains, including
any later contacts affected. This vector d is the input
difference. The control does not presume that a single swap
affects only one gain.

The [extraction](pulse_data.py) regenerates each history from
initialization and verifies its earlier receipt, including the
complete digest, two service orders in the original census and
the seals of 0, 319, 105 and 107. The histories have identical
earlier offers, readings and load comparisons within a mask.
They have the same ordering and loop reports on 4. At the next
opening the change of measured mean is d to roundoff. Use the
observed negative change of the [loop kick](WAVE.md) on 5
as the output r, with no angular projection. The separation
is one active reference interval on each origin's clock.

## 2a · Why adding oscillators cannot fix this response

For a proposed description admit any finite number of
stationary linear modes. Let D inject the measured impulse
into them, with the same adjoint detector. Take the initial
mode differences and the previous restoring difference to
be zero. Under the proposed oscillator step, immediately
after the impulse the displacement difference is Dd and the
negative change of the restoring impulse is a times Dd, with
one squared frequency coefficient per mode. The [finite
calculation](Impulse.lean) gives the measured cross response

$$
 v^\top r(d)=\sum_i a_i (Dv)_i (Dd)_i .
$$

It must be symmetric in v and d. With a linear injection it
must also be additive. For stable coefficients in [0,4]
and an isometric injection the work lies between zero and
$4\|d\|^2$, with $\|r\|^2\le 4d^\top r$.

All 2,108 within-mask pairs meet the work and norm bounds.
Yet every baseline has a pair with asymmetric cross response.
The largest discrepancy per mask ranges from 0.03493 to
0.10497. The sum of the two absolute cross errors must be
at least that discrepancy. This excludes the fixed reciprocal
linear interpretation at the stated $10^{-9}$ numerical
tolerance. It does not test infinitesimal reciprocity.

**A direct witness.** On mask 0, exchange 170 alone, 173 alone,
then both. The gains add on every edge. The three outputs at
170 are −0.163770, −0.101714 and −0.289117. The last differs
from the sum by −0.023633. The curls overlap only on ring 30.
Their values there are −1, −2 and −3.

## 2b · Which model predicts the difference?

The charge generator is central. Conditional on the common
past, the extra drift therefore multiplies a block by a scalar
phase. Around ring v the signed transfer circulation
$x=(Cd)_v$ gives changes in the complex reports

$$
 \Delta A=A_0(e^{ix/9}-1),\qquad
 \Delta B=B_0(e^{-ix/6}-1).
$$

A and B are the triplet and doublet traces. Use the first
nonzero single-swap contrast in archive key order per mask
and ring to infer the two coefficients. The [reader](impulse.py)
takes no private matrix as input. Compare with a linear law
through the same contrast and the origin.

| Test | Ring comparisons |
|---|---:|
| Calibration | 45 |
| Same nonzero input repeated | 313 |
| New nonzero input | 299 |
| No calibration for this nonzero input | 24 |
| Zero circulation | 24,267 |

The phase law predicts all 299 new contrasts to within
$5.5\times10^{-15}$ in maximum complex error. Of these, 249
come from double swaps. Linear extrapolation fails all 299 at
$10^{-9}$, with a maximum error of 0.212. These are numerical
checks under common detector errors. In particular, the direct
witness on 170 would have a standard deviation of 1.178 with
independent noise, about 50 times its magnitude. An individual
observer lacks the matched alternatives. The [ordinary
comparison](MIX.md) tests what a single delivery can resolve.

A description with a different measured source, extra initial
variations, nonlinear transport, an unmatched detector or a
different temporal identification remains open. Neither the
negative result nor the fitted phases establish an optical
depth, a universal gauge interaction or gravitational attraction.
