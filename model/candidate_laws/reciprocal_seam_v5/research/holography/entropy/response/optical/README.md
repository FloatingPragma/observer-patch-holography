# Two entropy readings on a source with unchanged mean work

**2a · Observer measurements.** A single source preparation at Y and Z permits a change of **0.65661726 nats per unit variation** in the entropy of the outgoing field while the entropy of the jointly retained input and output has zero derivative. The mean input and output energies agree. B's terminal stock frequencies through local count 6 and charge frequencies through count 8 stay fixed. Its charge frequency at count 9 detects the change. The calculations use fresh copies for every stop.

**2b · Common geometry.** If both registers described the same regional entropy at a stationary reference of fixed proper volume, they would demand incompatible area derivatives. They cannot both have stationarity residual below **0.3283 nats per unit variation** for the same area term. Which register, if either, enters that physical law remains open.

[Receipt](receipt.json) · [Independent interval calculation and native replay](frozen.py) · [Tests](test_frozen.py) · [Residual and optical identities](Frozen.lean) · [Underlying source and release](../README.md)

## Preparation and detectors

Use the [Level 10 manifest](../../../../../cloud/receipts/level10/manifest.json) SHA-256 `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667`, v5 job `20261216-v5-r13952-02`, shot 0, seed 2026120113. The [excerpt](../../level10.json) authenticates the enrolled order Y–D, X–B, Y–Z, Y–X for X, B, Y, Z, D at 14224917, 14224919, 14224950, 14224956, 14224951. These are **simulated isolated follow-ups**. Prepare Z vacant by the reserve permutation. Keep the labels at X, B, Y and D equal to 1, 3, 6 and 0. Choose the integer opening Y–Z field $E$ upstream. Other active links start blank. The [registered comparison](../../../../../SPEC.md#primary) accepts integer fields and external work. Different $E$ change the exterior sector. Each [release](../../../../../SPEC.md#release-and-detection) keeps its own exterior fixed.

Keep the lower Y–D opening and retention of the original single at X, a public selection of probability $3/8$ independent of $E$. Among these, Y–Z holds twice as often as it exchanges. Keep both outcomes, with no reweighting by what happened. Y reads the outgoing primary field $F=E+3J$ and Z its negative, with $J$ Bernoulli of mean $1/3$ on the selected ensemble. This follows from the two probabilities $1/4$ and $1/8$ in the [source test](../README.md). The work on this source link averages $(2\mathbb E E+3)/18$ and the total label inventory stays fixed. This controls one term of the energy account. Preparation costs, the external supply and all local stresses are separate observations.

On each accepted copy B starts with 3. Activate X–B and Y–Z together, then Y–X, and repeat. Count B's consecutive release records including its waits. Measure B's terminal label once at the chosen count. Its X–B field equals one minus its charge in thirds. Denote the four population frequencies by $B_j(k)$ for $k=0,1,3,5$ and set $C_j=B_j(1)+B_j(3)$. These are separate pooled marginals, without the source tag, intermediate measurements or joint correlations with Z.

The first activation expectation is controlled too. Each sharp launch has distinct labels, so both active swaps have zero mean. The [registered work reader](../../../../../../reciprocal_seam_v4/dynamics.py#L156) gives $F^2/18$ parked and $F^2/18+3\pi$ active, using six work units per phase. The replay checks both on every arm. Equal mean $F^2$ therefore controls the mean launch generator, without fixing later work.

## An exact family with the same early records

Consider separately the opening alphabets

* $L=(-6,-5,-4,-3,-2,0,3,5)$ within the v5 primary test range
* $W=(-78,-53,-28,-3,0,25,50,75)$, a higher electric cost control.

These settings were chosen by exploring supports and spacings for sensitivity. Each gives a deterministic comparison on the chosen domain. The prediction below is a mathematical implication within that domain. There is no independent field sample.

For an alphabet of size eight form a matrix of seven rows evaluated at each sharp input
$$
  1,\quad E,\quad E^2,\quad B_3(0),\quad B_5(0),\quad B_5(3),\quad B_5(5).
$$
Let $n$ be its alternating vector of seven-column minors, rescaled to $-1$ at $E=-3$ for $L$ and $E=-53$ for $W$. Define $p(t)=\mathbf1/8+t n$ with $|t|\le1/16$. The normalization minors have absolute values above $8\times10^{-22}$ and $0.002$ respectively. The [interval replay](frozen.py) verifies that $\|n\|_\infty<1.001$. Thus every mixture is positive and the cofactor identity fixes all seven readings exactly. Input mean $-3/2$ makes the selected mean work zero. The two mean energies $\mathbb E E^2/18$ and $\mathbb E F^2/18$ both equal $31/36$ for $L$ or $4609/36$ for $W$.

**Sufficiency of those rows.** At count 1 B sees a fair choice of the two colours. Let $P(d)$ be the two-stock transfer probability in the [source proof](../README.md), with diagonal phase difference $d$. After that first contact Y is vacant with probability
$$
  q=\frac{1+P((6E+9)/108)}{3}.
$$
The two possible labels at Z distinguish the alternatives. During Y–X the $E$-dependent electric phase is common at fixed Z. There is no interference between different Z values in a B marginal. During the next disjoint layer the middle link is constant in each block and the Y–Z unitary drops out of this marginal. Hence every B frequency at count 3 is affine in $q$. In particular $B_3(0)=qP(1/108)^2$ from the two successive transfers of the vacancy. Count 5 has only three independent frequencies. Every even count leaves the preceding B marginal unchanged. This proves exact equality of **all** terminal stock and incident field laws through count 6.

## Information and the additional comparison

Let $r_f=(2p_f+p_{f-3})/3$ with zero weights off the alphabet. For Shannon entropies in nats,
$$
 H(E,F)=H(p)+h(1/3),\qquad H(F)=H(r),\qquad I(E;F)=H(r)-h(1/3).
$$
The input and output jointly determine the placement. The field alone can merge two distinct source records. At uniform input the joint entropy attains its constrained maximum. Its derivative vanishes. The outgoing entropy slope is $-\sum_f r'_f\log r_f$. For $W$ only $F=0$ merges records, so the slope is exactly $-[n_{-3}\log3+2n_0\log(3/2)]/3$.

| Alphabet | $H(F)'$ | $C_7'$ | $C_9'$ | Capacity of $E\to F$ | Shortfall at uniform input |
|---|---:|---:|---:|---:|---:|
| $L$ | 0.65661726 | $-4.25927\,10^{-8}$ | $-5.54794\,10^{-6}$ | 1.77903522 | 0.01785076 |
| $W$ | 0.08325533 | −0.08983742 | −0.27121487 | 1.99999198 | 0.00011471 |

Capacity here means the maximum mutual information **per accepted trial**, restricted to this alphabet with the seven readings fixed. Those constraints leave exactly the line $p(t)$ until some weight vanishes. Since $H(r)''=-\sum_f (r_f')^2/r_f<0$, the unique zero of its derivative gives the global maximum. The interval bracket and tangent upper bound agree within $10^{-25}$ nats. Keeping the pair $(E,F)$ instead gives capacity $\log 8$. The counts of possible records are constant along the interior of the line.

One further scalar $C_7$ recovers the missing coordinate and predicts
$$
 C_9(t)-C_9(0)=(C_7(t)-C_7(0))\,C_9'/C_7'.
$$
The independent v5 replay agrees within $2\times10^{-12}$ with the calculated frequencies. For $W$ the two endpoint $C_7$ values differ by 0.01122968 and the $C_9$ values by 0.03390186. Resolving $L$ is much harder. An absolute frequency error $\epsilon$ alone gives uncertainty $\epsilon/|C_7'|$ in $t$ if the other calibrations are exact. The replay compares [native](../../../../../dynamics.py) primary and release with two independent propagated columns on the 24 permutations, using cumulative cut fields and 224-bit complex interval exponentials. It checks all four stock probabilities at all nine stops. The receipt rounds to 14 significant digits.

### Two changes at one reference

Take the uniform preparation on the 14 distinct entries of $L\cup W$ and extend both directions by zero. Both keep zero work and all early readings fixed at the **same** reference. The two rows $C_7,C_9$ restricted to their span have determinant $-4.86861\times10^{-7}$. They reconstruct both changes on this plane. The direction
$$
 z=n_L-\frac{C'_7(n_L)}{C'_7(n_W)}n_W
$$
keeps $C_7$ fixed too. It is admissible at least over $\pm1/32$ and gives
$$
 H(F)'=0.65661726237,\quad H(E,F)'=0,\quad C_9'=-5.41935814\times10^{-6}.
$$
The script checks these changes also on fresh native copies. For this comparison $C_9$ is the first distinguishing pooled colour report. Count 7 could have other distinguishing outcomes if a finer detector were used. The reconstruction excludes mixtures outside this two-dimensional span unless more independent constraints are provided.

## What a proper survey would decide

Apply [fixed-volume stationarity and the blind-transfer identity](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) conditionally on admitting $z$ at a stationary fixed-volume reference. Put $s=H(F)'$ and $m=\eta A'|_V$. The two register assignments have residuals $|s+m|$ and $|m|$, whose sum is at least $s$. Every area and volume readout depending only on the frozen frequencies and moments is constant along $z$. Such an area cannot cancel $s$ for any gain. If $|S_{\rm region}'-s|\le\epsilon$ and $|S_{\rm region}'+m|\le\delta$, then
$$
 |m+s|\le\epsilon+\delta .
$$
Thus a positive gain requires contraction when $\epsilon+\delta<s$. The [matched-radius volume comparison](../README.md#2b--fixed-volume-and-fixed-radius) would require $3\eta V'|_\ell/\ell$ in the same interval up to its separate small-ball error. These are quantitative tests of identification. Work equality alone supplies no proper volume. The joint entropy maximum over this preparation family supplies no independent generalized entropy ceiling.

**Remaining optical freedom.** Adapt the [round-shell test](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3927) to a static de Sitter reference. Even grant exact central radial light times, proper radial lengths and stationary clock rates. Set $x=r/\ell$ and $0<\sqrt K\ell\le1/2$. Consider
$$
 ds^2=-\cos^2(\sqrt K r)dt^2+dr^2+
 \left[\frac{\sin^2(\sqrt K r)}K+\lambda r^2 x^2(7x^2-5)/2\right]d\Omega^2.
$$
For $|\lambda|\le0.1$ the centre is regular and the angular coefficient positive away from it. All the radial observations agree for every $\lambda$. The volume perturbation through $\ell$ is exactly zero because $\int_0^1(7x^6-5x^4)\,dx=0$. The area shift is $4\pi\ell^2\lambda$. The constant family and either sign of $\lambda'(0)$ are compatible with these data in the absence of another coupling. Exact de Sitter throughout would remove this freedom by assumption. This is a finite shell ambiguity. It does not assume uniform control as $\ell$ shrinks.

One calibrated intrinsic great-circle length $D$ on the boundary suffices in this round class since $D^2=\pi A$. At the fixed-volume reference the outgoing entropy assignment predicts $2\eta D D'/\pi=-s$ within the two errors above. A constant circumference gives zero. This tangential comparison, or a theorem determining it from the same measured source, remains open. A material exchange probability has no demonstrated conversion into that length.

## Replay from RER

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.response.optical
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/entropy/response/optical
python -B -W error -m "$pkg.frozen"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Frozen.lean")
```
