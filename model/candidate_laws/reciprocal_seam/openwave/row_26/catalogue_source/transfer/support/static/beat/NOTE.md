# Read the stored work as a clock

**The six screening exchanges themselves give a relative phase of −1/18 radian per free record.** A separate calibration removes a fixed electric phase offset. Interchanging one lower with a neutral upper stops the predicted beat. Interchanging both reverses it. These are predictions of the electric action on the [native stationary source](../NOTE.md), with a supplied coherent comparison. The action gain is the same quantity the [two local stations](../../../../../../row_27/catalogue_link/geometry/transfer/gain/NOTE.md) test independently.

[Replay](read.py) · [Predicted counts](readings.json) · [Independent expansion of the order probabilities](test_beat.py) · [Finite implications](Beat.lean)

## Which records are needed?

Use the parent acquisition on footprint 79044661257994 in blocks 1485 and 1486, release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. Short addresses omit 1553752000. The main preparation has centres 916 and 924. The same check covers the four five-contact placements. The archive gives the geometry. The order banks are simulated follow-ups.

The observers keep the same c3 comparisons and c6 clock convention. After the common preparation there are $m$ disjoint colour-vacancy swaps across a cut. Use the [local order analyser](../../../../../../row_28/record_ball/capacitor/tick/README.md) on each pair. For original and exchanged order let $Z$ give signs $+1,-1$. Let $X$ be the swap with its electric translation and $Y=iXZ$. Split each order by $(I-iY)/\sqrt2$. Wait $n$ common free intervals with no intervening material read. On separate copies measure either $X$ or $Y$ at each pair. The stocks are singles and vacancies. There is no strict repair.

Multiply the signs and correct by $(-1)^{\lfloor j/2\rfloor}$ for $j$ choices of $Y$. Draw settings uniformly within the even and odd banks. Keep every exit. Let $p,q$ be their positive fractions. Then
$$
 G_n=2^m[(p-1/2)+i(q-1/2)]=\left\langle\prod(X+iY)\right\rangle.
$$
The product maps the all-exchanged order to the original order, translating the links back, and annihilates every other input order. It multiplies that matrix element by $2^m$, cancelling the split weights. Only the comparison of all early with all late writes survives. Intermediate orders can radiate. No statement about the silence of an individual split copy is needed. Copying one order to an unread record destroys the signal. The independent test expands all 32 or 64 branches, including unrelated environment vectors on intermediate branches and this erasure control.

## Why the beat persists

Let $S$ be the two centres and their six original neighbours, $Q$ their total charge before splitting and $d=-D^T 1_S$ the full outward exchange. The replay checks $C^Td=0$ including every adjacent face and $\|d\|^2=m$. Gauss gives $E\cdot d=-Q$ even with arbitrary common transverse fluctuations. The magnetic factor commutes with the translation. For the declared c4 quadratic electric phase the early arm gains
$$
 \phi_Q=-\gamma(m-2Q),\qquad\gamma=1/108
$$
in one step relative to the late arm. The free step preserves the same outward sum. Thus $G_n=\exp(in\phi_Q)$ for all counts on this uninterrupted programme. Lean checks the induction with the single-step scalar commutator as premise. The matched clock price at $Q=0$ is $-3\phi_0=m/36$, independently comparable to the reversible work of the full exchanges. The multiplier 3 uses the declared step $1/3$.

On control copies exchange first one and then both lowers with the neutral uppers at 664 and 968 before splitting. The receipt gives the contact indices in the parent ordering. The reverse approach restores all relays. Every assay still starts with the same colour and vacancy. The enclosed charges are 0, 3 and 6. The one-count predictions on six exchanges are

| Enclosed | Positive even | Positive odd | Relative phase |
|---:|---:|---:|---:|
| 0 | 0.5156008935 | 0.4991323909 | −1/18 |
| 3 | 0.5156250000 | 0.5000000000 | 0 |
| 6 | 0.5156008935 | 0.5008676091 | +1/18 |

Divide each signal by the corresponding count-zero reading. The phase difference between the first two preparations divided by six measures $\gamma$ on the small-angle branch. A fixed additional term linear in electric flux contributes the same phase per count to all three preparations and cancels. A term depending on the charge sector could evade that calibration. Use the first two readings to predict the **third** relative to the first through count 18. The rounded complex ratios agree within $10^{-6}$. A selective extra phase of 0.001 radian fails the check. An affine shift in sector-dependent phase can still mimic a different coefficient. The isolated price is the quadratic field contribution under the stated action convention.

Absolute error $e$ in each positive fraction changes $G_n$ by at most $2^m\sqrt2 e$. At unit visibility the phase error is bounded by the arcsine of that number if it is below one. Four phases enter the estimate before dividing by six. The saved probabilities use rounding to ten decimal places. No empirical sampling accuracy is assumed.

## What reaches an exterior observer?

Compare the **full** switched and unswitched preparations without a split. The free electric readings differ only by $d$ at all times. A protocol of exterior electric and magnetic reads and matched exterior current writes whose endpoints avoid the altered owners preserves this relation. Every exterior read agrees. By induction its adaptive choices and entire output history agree too. Lean states the sufficient commutation and readout conditions. This argument does not cover journals that relay an interior record, a probe entering the cut, or a new identification of proper geometry from the records. Seeing the frequency here establishes an electric work comparison. Universal clock shifts, proper area and free acceleration still require their own implication.

Run from RER with the parent dependencies. Omit the Collider switch for saved geometry.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static.beat
d=$(printf %s "$m" | tr . /)
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Beat.lean")
~~~
