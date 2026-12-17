# Can the surviving relay's local clock give the exterior lapse?

**2a · A held test.** On the loading arm, compare the tick rates at
settings 18 and 14. The predicted slope of their log ratio is zero
per admitted pair and **−2.43760** per offer. On the proposed spatial
ruler, a static vacuum would require **−4.21579**. The transfer at fixed
total predicts zero in all three cases. This is a calculation from the
relay rules. No physical clock comparison has been observed.

Use the [station experiment](../row_26/STATION_RATIO.md)
on v5 World fork 204, Level 202 job `20261216-v5-r13952-02`, shot 0.
A and C are 1600534730 and 1600534731. The settings are angular
programs, with no new physical homes. Compare the same offered centre
and displaced neutral labels. On successive admitted reports, keep the
polar sign and ask one sharp AC question to get a fair second sign.
Use the [paired tally](../../research/holography/common/settled/skytime/README.md).
The conditional polar law at setting $i$ has fixed mean $r_i$. Thus
ticks per admitted pair have rate $N_i/\sqrt2$, and per offer
$q_iN_i/(2\sqrt2)$, for admission $q_i$. A fresh sign per admitted
report and a retained order are required. This is a proposed follow-up
to aggregate counts. The fair AC comparison is extra apparatus.

## Keep the station labels fixed

At $n=24$, let $\theta=\pi/n$, $r_i=\sin(i\theta/2)$,
$N_i=\cos(i\theta/2)$ and $F_i=-2\cot(i\theta)$.
Stop at $s=20$. Beyond launch 12 the normalized net current is one
for loading and zero for transfer. The [visit comparison](../row_26/station_input.json)
with zero departure count at the stop gives
$$
 q_i=\tfrac12(1+2\epsilon h_{s,i})+O(\epsilon^2),\qquad
 h_{s,i}=N_i m(F_s-F_i),\qquad m=\sin\theta/\theta
$$
for loading in the long survival law. Here $\epsilon$ measures the
weak source variation in the relay normalization. No endpoint
probability from a finite-strength arm is treated as a derivative.

**2b · What the metric requires.** Grant the angular Fisher ruler
and the [exterior hypothesis](exterior_clocks.md) with this same
mass slope $m$. The areal position of a fixed setting moves to
$r_i(1+\epsilon h_{s,i})$ in reference units. These are comparisons
between stationary preparations. Differentiating the square-root
vacuum lapse there gives, up to a common clock gain for that run,
$$
 L_{s,i}=-mK_i-r_i^2h_{s,i}/N_i^2,\qquad K_i=1/(r_i N_i^2).
$$
Thus compare $L_{20,18}-L_{20,14}$ with $2(h_{20,18}-h_{20,14})$
or zero. Dropping the second term in $L$ would silently hold the
areal positions fixed while varying their scale.

## A second stop rules out arbitrary local admission gains

Repeat loading with receiver 21, using the same ladder. This is a
held setting. The separate experiment with a stop at 21 tested a transfer.
Allow a different differentiable positive clock at every station,
with source dependence **only through its own admission probability**.
Keep each clock unchanged between the two choices of stop.
Its log slope is $b_i h_{s,i}$ with arbitrary $b_i$. Define
$u_i=N_i(b_i+r_i^2/N_i^2)$. The mismatch divided by $m$ is
$$
 E_{s,i}=K_i+u_i(F_s-F_i).
$$
For all clock ratios to agree, each row $s$ must be constant in $i$.
Subtracting the two rows forces all $u_i$ equal. Then $K$ would have
to be affine in $F$. In fact $dF/dr=1/(r^2N^3)$ gives
$d^2K/dF^2=r^3(5-3r^2)>0$. Two stations alone allow the secant
slope for every $u_i$. One receiver alone allows $E_{s,i}=0$
by choosing each $u_i$ separately.

At 14, 16, 18, interpolate the outer two $K$ values at $F_{16}$.
The excess over $K_{16}$ is $D=.46873235$. Apply this same contrast to
$$
 (F_{21}-F_i)E_{20,i}-(F_{20}-F_i)E_{21,i}
 =(F_{21}-F_{20})K_i .
$$
In each row the weights of the endpoints sum to the magnitude
of the middle weight. Therefore at least one endpoint-to-middle
log ratio slope must miss by at least
$$
 \frac{mD(F_{21}-F_{20})}{F_{21}+F_{20}-2F_{16}}>.10657.
$$
[Exact continuation counts and interval tests](relay_lapse.py) check
the bound also at survival depth $2n^2$. Replace $F$ by its finite
resistance coordinate, with increments $1/(mkT c_i)$ from the
finite conductance and loss-normalized count. The change is below
$10^{-14}$ across this band after aligning origins. The target
remains the specified constant-$m$ exterior. A finite spatial
secant by itself grants no pointwise mass law.

This excludes the stated clock class, even with free common gain.
A [comparison of ordered signs](tally_gradient.md) recovers a spatial
gradient with a different rule. A reader of signed currents, individual histories, neighbouring
stations or the stop choice can respond differently. The bound
is for ideal rate slopes. Empirical errors and geometric systematics
would have to resolve it.

```sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/row_27
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d/relay_lapse.py"
```
