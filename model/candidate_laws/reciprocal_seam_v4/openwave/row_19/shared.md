# What a shared comparison adds at fixed electric readings

**[What the Einstein premise test supplies](../row_26/code_stationarity.md).** The inherited six-owner comparison links local exchange signs to a change of exterior completion count. A geometric identification would be one step toward a calibrated coupling. The excess contribution from shared records would still need an independently predicted amount and radial profile.

**Reading the stock once and ignoring the answer changes the conserved
price.** The same intervention raises it on one preparation and lowers it
on the other. The local charges and the two electric readings at the
intervention stay identical to those of the corresponding uninterrupted
copy. Later charge records alone resolve the sign of the change.

[Raw frequencies](shared.json) · [Replay](shared.py) · [Tests](test_shared.py)
· [Six screening contacts and calibration](../row_26/screening.md)

## One additional record

Use each of the six [deposited pairs](../row_26/screening.json) separately,
starting with 1553752919 → 1553752917. The acquisition is
`20261203-electric-seams-v1`, run `level202-r7904`, blocks 1485 and 1486,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are v4 simulations on the recorded contacts. The same sharp exterior
is held on both arms. The colour starts on the donor in low and on the
receiver in high.

After the first matched comparison let one copy continue undisturbed.
On the other, the receiver records the stock once. Keep both outcomes
with their actual probabilities. The mark remains distinguishable during
the rest of the trial. Simply discarding a label from a completed analysis
would have no such physical effect. Compare fresh copies stopped after
each further delay. No other contact or face evolves.

| Receiver rate on low | Count 1 | Count 2 | Count 3 | Count 4 |
|---|---:|---:|---:|---:|
| Uninterrupted | .499996272 | .999965254 | .499941694 | .000000003 |
| Marked | .499996272 | .500000000 | .500003728 | .500000000 |

High gives the complements. Write $p=P_1$ for the first low rate.
In each continuing copy the constant generator has mean
$W=\chi\langle E^2\rangle+2go$, where $o$ is the odd exchange rate
including the writes, $g=\pi/4$ and $\chi=1/108$.
The mark preserves the entire sharp joint table and sets $o=1/2$.
On low the measured rate rises from .497052708, on high it falls from
.502947292. By the [pair identity](../row_26/screening.md) the price
shifts are exactly **$+\chi p$ and $-\chi p$**, respectively. Each
magnitude is .004629595 radians per comparison, or .083332712 in the
parent work units after summing six independent differences. This is
the mean carried by the released pair after the intervention. A complete
budget would also measure the work exchanged with the marking apparatus.

## Reading the price without the exchange port

Calibrate with just the [unmarked low rates](../row_26/screening.json)
$P_1,P_2$. For $w^2=g^2+(\chi/2)^2$, define

$$
 C=P_2/(2P_1)-1=\cos(2w),\qquad
 D=1-2P_1/(1-C)=\chi^2/(4w^2).
$$

For any preparation in the two-word sector, three consecutive receiver
rates give

$$
 \bar q=\frac{q_0-2Cq_1+q_2}{2(1-C)},\qquad
 \frac{W-g-\chi/2}{\chi}=\frac{\bar q-1/2}{D}.
$$

Indeed the two generator prices are $g+\chi/2\pm w$. On their respective
eigenvectors the receiver probabilities are $1/2\pm\chi/(4w)$, by the
diagonal of their spectral projectors. Any cross term oscillates at
$2w$ and cancels from the displayed average. Thus differences in units of
the sharp high minus low gap need no phase lift or supplied numerical
generator rates. This uses a common, repeatable two-word generator.
Two consecutive rates alone can conceal a price difference above 1.57
radians on unknown inputs, as the [explicit opposing rays](test_shared.py)
show. For the fourth stop the prediction
$q_3=q_0+(1+2C)(q_2-q_1)$ agrees on the marked minus uninterrupted
contrast within five parts in $10^{12}$.

The small $D$ of about .00003475 limits resolution. At absolute error
$10^{-6}$ per rate, including both calibrations, the signed price shift
on low lies between .349 and .702 sharp gaps and on high between −.702
and −.349. The test bounds $C$ by its extreme ratios, lets $P_1$ vary
independently again, and evaluates all corners. The denominator stays
positive and each one-variable restriction is linear fractional. These
are required accuracies on simulated probabilities. On the neutral
upper control, the mark changes the next stock rate by a full half
but leaves the price unchanged. There $D=0$ and the reader declines
to infer a price.

## A constraint on the gravity interpretation

Mix low and high equally. Apply the mark with probabilities $(1+t)/2$
and $(1-t)/2$ respectively, $|t|\le1$. For the pair alone at count one,
ignore the preparation and apparatus flags. Both stock probabilities
remain 1/2 and the electric table is fixed. The mean price is
$g+\chi/2+t\chi p/2$. The uninterrupted low and high amplitudes are
orthogonal columns. Their coherence terms are opposites with magnitude
$\sqrt{p(1-p)}$. The paired register therefore has eigenvalues
$1/2\pm t\sqrt{p(1-p)}/2$. At $t=0$ its entropy derivative vanishes
while the price derivative is positive. Even a complete two-word entropy
at this reference cannot have a nonzero common gain against that price
on this tangent. If admitted as a fixed-volume regional entropy, it
would require zero first area change by stationarity.

The [earlier joint record](../../../reciprocal_seam/openwave/row_19/TWO_COLLAR_SOURCE.md)
measured a reference-dependent score. Here the measured shared quantity
is a signed contribution to the conserved one-contact generator.
Neither its identification with ordinary-normalized stress nor the choice
of regional reference follows from this measurement. The
[contact action](../consensus/area_action.md) uses a different register.
The [finite subtraction](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean#L149)
requires matched ordinary stress, coupling and geometry. The
[gravity chain](../../../reciprocal_seam/openwave/row_19/GRAVITY_CHAIN.md)
also needs pressure and support work, positive enclosed active mass, and
an independently predicted profile for motion and light. This comparison
alone fixes none of those quantities.

Run in RER with the project Python.

~~~sh
python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_19.shared --verify
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_19
~~~
