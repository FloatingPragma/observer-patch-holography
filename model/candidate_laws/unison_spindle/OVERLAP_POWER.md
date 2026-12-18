# Can a second instrument predict how well two reports can be told apart?

**2a · On 180,720 contact comparisons the meters resolve a common
electrical signal.** The opening and closing readings alone put
their total distinguishability between 1,605 and 4,344 nats.
Using the transfers and loop meter instead gives 3,829 to 4,389.
These are rounded limits with at least 95% joint coverage for
the pooled totals under the specified detector model. The
[statistical ruler](LABELLED_RULER.md) uses precisely this
quantity. Its relation to physical energy remains open.

[All measurements](overlap_power.json) · [Reader](overlap_power.py) ·
[Independent checks](test_overlap.py) · [Clock comparison](OVERLAP_CLOCK.md)

## What two receivers can check

**1 · Preparation and 2b · agreement.** Keep the eight
[fully settled Spindle histories](manifest.json), first to last
active write, including the repair that settles each sphere.
Compare receipts of 0 and 79 on the 80-home spheres and of 0
and 319 on the 320-home spheres. The opening comparisons, contact
transactions and stopping record are shared. Use every contact
once per active label, with 58 labels on L1 and 362 on L2.
No observer travels between different histories. Pooled results
are external checks. Use the same [public packets](https://floatingpragma.ai/experiments/lss202-data.html#data-spindle)
as for the incoming field. Here we retain **all** edge components.
The [horizon analysis](HORIZON.md) uses only eight circulations.

For each write let $O$ be the opening average and $C$ the closing
reading. Both have independent Gaussian meter errors of variance 3.
Condition on initial loads, settings, measured opening differences,
service layout and transaction history. Those differences have
independent noise from the averages at the declared equal precision.
The retained errors do not feed back into the repair or select
its stop. As in the [electric balance proof](../unison_loom/BALANCE.md),
put

$$
Y=C-O,\quad X=J-Bz,\qquad
z=(2\Im\operatorname{tr}_3-3\Im\operatorname{tr}_2)/5 .
$$

$J$ is the gain of the lower home, checked at both ends. $B$
is the signed ring incidence matrix including the step $1/3$
and inverse corner mass. On this calibration $X$ and $Y$
independently measure the mean impulse $I$, with covariance
$U=(39/25)BB^\top$ and $6\,\mathrm{Id}$ respectively. This works
even on the long histories with no trajectory forecast.

## A source that can be estimated in two ways

For the **same contact**, the relative entropy between the two
Gaussian electric laws is $s_e=I_e^2/6$ nats in either direction.
It is also the expected log likelihood advantage of the correct
mean over the old one for a fresh closing observation. The Shannon
entropies of the two readings are equal. This distinction matters
for entropy stationarity.

Use $S=\sum s_e$, summing over contacts and times. The respective
unbiased estimates are $(Y^\top Y-6N)/6$ and
$(X^\top X-\operatorname{tr}U)/6$ with $N$ scalar comparisons
and block covariance over all writes. The cross estimate
$X^\top Y/6$ is also unbiased. All three reuse the same packets.

| Histories | Comparisons | Electric | Transfer and loop | Cross |
|---|---:|---:|---:|---:|
| L1 | 6,960 | 210.44 | 300.48 | 276.51 |
| L2 | 173,760 | 2,756.35 | 3,805.09 | 3,680.17 |
| All | 180,720 | 2,966.79 | 4,105.57 | 3,956.68 |
| Without L2-6093 | 101,520 | 2,182.68 | 2,602.42 | 2,466.36 |

For $Y$, invert the noncentral chi-square law of $Y^\top Y/6$
with $N$ degrees and noncentrality $S$. For $X$, let
$L=\|U\|_{\rm op}$, $V=\operatorname{tr}U^2+12LS$ and
$t=\log 80$. Except with probability at most $e^{-t}$ in each
tail, the error in $X^\top X-\operatorname{tr}U$ around $6S$
is between $-2\sqrt{Vt}$ and $2\sqrt{Vt}+2Lt$.
To see this, diagonalize $U$. A centered squared Gaussian with
variance $a$ before squaring and mean $m$ before centering
has log moment generating function
$-ua-\log(1-2ua)/2+2u^2am^2/(1-2ua)$.
Sum and bound it by $u^2V/(1-2uL)$ on the positive side and
$u^2V$ on the negative side. Exponential tail optimization gives
the limits. Invert them for $S$. Use the same tail allocation
for the electric limits. The separate subsets are sensitivity
checks. Differences between closing and the **next** opening
give a cancellation control with 178,320 entries, upper tail 0.857.

## Test the angular comparison without fitting the force

Assign contact bearings $p_e$ by the [Maxwell convention](../unison_loom/MAXWELL.md),
the normalized sum of the two home directions on the round
mesh. Let $H$ contain the constant, three dipoles and five real
quadrupoles at those bearings. These nine columns span the
directional weights $(\gamma+w\cdot p_e)^2$. No tenth independent
column arises because every $p_e$ has unit length.

Set $R=Y-X$, $V=6\,\mathrm{Id}+U$ and $M=X+UV^{-1}R$.
Under the common-mean hypothesis the two Gaussian vectors
$M$ and $R$ have zero cross covariance and are independent.
Condition on $M$. Sum $H^\top\operatorname{diag}(M)R$ over
writes and whiten with the sum of
$H^\top\operatorname{diag}(M)V\operatorname{diag}(M)H$.
This tests the directional agreement of two readings. The
construction supplies the bearing and does not test an actual
change of inertial frame.

| Comparison | Squared whitened residual on nine directions | Upper tail |
|---|---:|---:|
| Original | 10.38 | 0.321 |
| Reverse the entire predicted current | 2,559.90 | below numerical range |
| Omit all transfers | 8.24 | 0.511 |
| Omit loop force | 23.73 | 0.00476 |

**A missed change.** The third row shows the angular test alone
has a blind spot. Without transfers the template lies in the loop
subspace, orthogonal to home gradients at constant weight.
Two subsequent checks isolate the omitted terms.

* Let $D$ sum the three signed contacts at each home. The recorded
  end loads minus opening loads give $\Delta q$. Since $DB=0$,
  $DI=\Delta q$. The minimum norm solution $g$ lies in the row
  space of $D$. Thus $g\cdot I=\|g\|^2$. Regressing $Y$ on $g$
  gives **0.9997 ± 0.0430** with one conditional standard error.
  No transfers predicts zero, 23.24 standard errors away.
  The load records alone imply $S\ge\sum\|g\|^2/6=540.55$
  to the displayed precision.
* Under no loop force the projection of $Y-J$ on $X-J$,
  divided by $\sqrt6\|X-J\|$, is standard normal conditional
  on that independent guide. The observed projection is 24.96.
  Removing the longest history still gives 19.99.

This comparison establishes an observable source of information
in the reports. Equating nats of distinguishability to a modular
energy, a stress or a gravitational coupling needs its own
calibration. No gravitational equation was used to obtain these
numbers.
