# Can an observer tick at the rate the spatial field predicts?

**2a · Yes, on repeated comparisons.** A and C issue a tick only when
their tally reaches a new high. Increasing the load brings the observed
rate down from .07055 to .06020 ticks per admission at settings 14–18.
Moving the same amount from one route to the other gives no resolved
change. Both the rate and the waits until a tick were predicted from
the three possible answers at each setting.

**2b · What this buys OW-26 and OW-27.** There is a positive clock for
the proposed exterior response. At finite spacing its corrected slope
is **exactly the spatial measurement again**. It cannot distinguish a
static vacuum from the same spatial metric with a different physical
clock rate. A second instrument must make a prediction using its own
timing records. The [material check](../row_27/material_rate.md)
shows why the response of a probe to the preparation matters.

[Plan](RECORD_CLOCK_PLAN.md) · [Ordered comparison](record_clock.py) ·
[Counts and hashes](record_clock.json) · [Tests](test_record_clock.py) ·
[Finite algebra](RecordClock.lean)

## What the receivers do

Use v5 World fork 204, Level 202 job `20261216-v5-r13952-02`, shot 0.
A and C are 1600534730 and 1600534731. The
[station experiment](STATION_RATIO.md) fixes the eight-home preparation,
both 54-visit programs and the two exposures. Compare the equal mixture
at active fractions $1/2\pm1/16$ per program. On transfer, reverse
the second program's shift. The [relay](../../research/holography/common/settled/survival/README.md)
provides a positive count, negative count and blank count per setting.
These settings are questions at registered homes. Treating them as
distinct physical radii remains a hypothesis.

The new experiment draws **with replacement** from each registered
triple. It simulates the ordered reset protocol conditional on those
frequencies. The source SHA-256, manifest and extract digests are in
the receipt. The archive and the relay totals alone supply no such
order. For example, twelve positive increments followed by eight
negative ones give twelve ticks. Reversing that order gives four.

1. Start an attempt. Choose lower or upper setting fairly by a fresh
   sharp AC comparison of a neutral and a vacancy. Stay on that side.
2. On each offer, take the answer and two more independent fair AC
   readings. Add their difference to a tally starting at zero.
   Stop on admission, or fail on the first return to zero with a
   blank. A simultaneous admission wins. After failure start again.
3. For an admitted answer write its sign on the upper setting or the
   opposite sign on the lower one. Add it to the running sum. Tick
   once on a new high above the initial zero. This needs only a
   counter of the deficit below the high and a tick register.

A and C can compare admissions, attempts and all offers separately.
The simulator draws the fair bits directly. The number of extra sharp
comparisons is attempts plus twice offers, excluding preparation,
copy costs and the optional thinning bit per offer. No elapsed time
is assigned to a controller step.

## A prediction about the next tick

Write $q$ for the fraction admitted per offer and $u$ for the sign
mean given admission. With fair AC answers the probability that the
difference tally is zero after $j$ offers is $\binom{2j}j/4^j$.
Its generating function is $1/\sqrt{1-z}$. Decomposing paths at the
first positive return gives return generating function $1-\sqrt{1-z}$.
Failure requires blanks all the way through this return. Substituting
$z=1-q$ gives success probability $\sqrt q$. An attempt uses
$1/\sqrt q$ offers on average, since each live offer has probability
$q$ of ending it by admission.

For the lower and upper offers let $a=\sqrt{q_-}$ and $b=\sqrt{q_+}$.
At each admission the oriented sign has mean
$$
 \mu=\frac{b u_+-a u_-}{a+b}.
$$
The rate of ticks per admission tends to $\max(0,\mu)$. Indeed
the sum at step $k$ differs from $k\mu$ by $o(n)$ uniformly for
$k\le n$ by the strong law, separating a finite initial segment.
Taking the maximum preserves that error (Lean `high_bound`).
Reversing orientation changes $\mu$ to $-\mu$. Per attempt multiply
by $(a+b)/2$. Per offer multiply by $ab$. The latter uses the mean
attempt length $(1/a+1/b)/2$ and includes failures.

Here $\mu>0$. The successive waits between ticks are independent
first passages to $+1$ with positive step probability $p=(1+\mu)/2$.
For lengths 1, 3 and 5 the probabilities are $p,p^2(1-p)$ and
$2p^3(1-p)^2$, by listing paths which stay at or below zero until
the last step. At positive load on 14–18 the first 16,384 full waits
include 8,685, 2,120 and 1,115 such waits. The final censored wait
in each bank stays in the receipt.

| Settings and arm | Predicted per admission | Recorded per admission | Per attempt | Per offer |
|---|---:|---:|---:|---:|
| 12–14 load − | .04526 | .04609 | .03174 | .02187 |
| 12–14 load + | .04119 | .04153 | .03009 | .02180 |
| 14–18 load − | .07080 | .07055 | .04905 | .03413 |
| 14–18 load + | .06007 | .06020 | .04326 | .03108 |
| 14–18 load +, thin by half | .06007 | .06130 | .03116 | .01583 |
| 14–18 transfer − | .06527 | .06535 | .04621 | .03268 |
| 14–18 transfer + | .06526 | .06452 | .04564 | .03230 |

Each of nine runs has $2^{22}$ attempts. Both 12–14 transfers
are included in the checks. With $n$ admissions the two-sided
error per high rate is $\sqrt{2\log(2/\alpha)/n}$ at
$\alpha=10^{-8}$. Conditional on the count, signs are independent
with the same mean. Apply the exponential maximal inequality to
the centered partial sums in both directions, using moment bound
$\exp(t^2/2)$ per step and optimizing over $t$. The widest band
is .0043 with thinning, .0037 otherwise. The two 14–18 loading
bands are disjoint. Reversing the signs gives at most 16 ticks
in any run. For each wait frequency use half that error formula
at the fixed sample of 16,384 waits. A shortage would fail the check.
Each attempt succeeds with probability above .508. Hoeffding gives
probability below $e^{-500000}$ of fewer than a million admissions
per run. With at least that many and forward drift above .041,
the forward band guarantees more than 33,800 ticks. The reverse
high needs only its upper tail since its limiting rate is zero.
The unused lower-tail allowance covers the shortage probability.
The chance of any failure across all 45 bounds is at most $4.5\,10^{-7}$
by a union bound. These errors concern resampling
alone. They exclude uncertainty in the input frequencies and any
systematic error in the preparation.

## Why a successful clock comparison can repeat the ruler

This calculation uses the weak response of the calibrated
[relay](../../research/holography/common/settled/survival/FLUX.md).
The finite-load differences above are **not** used as derivatives.
Take $u_\pm=\sin(\chi\pm d)$ and $q_\pm=q_0(1+2\epsilon h_\pm)$
to first order. Write $r=\sin\chi$, $N=\cos\chi$, $s=\sin d$,
$c=\cos d$. At zero load the rate per admission is $Ns$.
Its log slope is
$$
 L=\frac{rc}{2Ns}(h_+-h_-).
$$
For smooth profiles this tends to $r h_r$. The proposed Fisher
ruler changes the areal coordinate of a fixed setting by $rh$.
At fixed measured radius the corresponding log slope becomes
$L+r^2h/N^2$. With $h=NH$ and $F=-2\cot(2\chi)$ it yields
$-rN^2(L+r^2h/N^2)=-dH/dF$ in the limit. This is the candidate
mass response in normalized ruler units.

There is an exact finite version. Use $0<\chi-d<\chi+d<\pi/2$.
The symmetric correction below cancels a constant $H$ and gives
one for a unit slope in $-F$. For **any** two endpoint values,
$$
 -\frac{r N^2(r^2-s^2)}{r^2(1-2s^2)}
 \left(\frac Lc+\frac{r^2(h_-+h_+)}{2cN^2}\right)
 =\frac{H_- - H_+}{F_+ - F_-}.
$$
Indeed $N_\pm=Nc\mp rs$ and
$F_+-F_-=2sc(1-2s^2)/((r^2-s^2)N_+N_-)$.
Lean `secant` checks the remaining algebra. The correction is a
spatial calibration. A finite secant is an average over that interval.

The [interval calculation](test_record_clock.py) uses the exact
continuation counts at depth 1,152 with 24 intervals. It changes
the stop and the reference clock without changing the source.
For the other two clocks replace $L$ by $L+(h_-+h_+)/2$ per attempt
and $L+h_-+h_+$ per offer. The table gives inferred load slopes.

| Settings | Stop | Per admission | Per attempt | Per offer |
|---|---:|---:|---:|---:|
| 12–14 | 20 | .99715 | .30532 | −.38650 |
| 12–14 | 21 | .99715 | .01184 | −.97346 |
| 14–18 | 20 | .99715 | .73907 | .48099 |
| 14–18 | 21 | .99715 | .59006 | .18298 |

The transfer gives zero throughout. Only the admitted clock gives
the expected flux on both intervals at both stops. This extends the
[signed gradient](../row_27/tally_gradient.md) to an actual sequence
of positive ticks under the reset protocol. Its agreement with that
gradient follows from how the clock is built. The required independent
test is still a comparison of clocks or free motion which can change
at fixed spatial readings, as in the
[pressure alternative](../row_27/exterior_clocks.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_26
.venv/bin/python -B -Werror -m "$p.record_clock"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_record_clock"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_26/RecordClock.lean
~~~
