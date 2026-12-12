# Can two different stocks pass the full two-fermion motion test?

**Two distinguishable stocks of equal charge reproduce the entire antisymmetric two-body evolution on this guide.** Single-stock measurements predict six line energies and six signed currents at each of two exchange strengths. The largest observed discrepancies are 0.000073 exchange units and 0.000055 pitches per neutral exposure. A local load record still distinguishes the stocks. This gives a control for what an apparent fermion mass would mean.

[Receiver simulation](charge_spectrum.py) · [Integer matrix check and flights](test_charge_spectrum.py) · [Matched deliveries](../catalogue_balance/SUPPLIER.md) · [Earlier neutral interchange](NEUTRAL_EXCHANGE.md)

## Two deliveries, one electric response

Use the [guarded junction](GUARDED_SCALE.md) at 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. A, H, B, C and D are 1553752664, 1553752688, 1553752667, 1553752665 and 1553752666. The early and delayed split allow B to see either a lower or a double for the same electric history when H ultimately returns upper. Here we prepare each stock at A in a separate experiment, then a lower at A with an additional double at B. H and the rest of the supply are parked during the measurement. The joint input is a new preparation.

Enable signed exchanges on AB, BC and BD. Park repairs and the face step. Prepare opening readings $(0,0,1)$ in thirds. The extra third on BD breaks the C,D symmetry so all the lines below can be reached from the opening. The phase controls, clock filter, field preparation and simultaneous contact exposures are supplied on replicas. Each stock carries $-3$ thirds. Write $n_i=1$ for either stock and zero for vacancy. The readings are

$$
(3(1-n_A),3n_C,1+3n_D),\qquad
V=(1-n_A+n_C+n_D)/4+n_D/6.
$$

Here $V$ is the increase of the sum of squares divided by 36. This holds for both the single and joint openings. On one stock the generator is

$$
h=\operatorname{diag}(0,1/4,1/2,2/3)
+\frac J2\sum_{ab}(|a\rangle-|b\rangle)(\langle a|-\langle b|).
$$

The neutral clock stays fixed when the changed law halves the gain $J$ on exchanges involving charge. The singles return identical motion and electric records. The load test on another copy with a blank neighbour gives a quiet single with outward transfer three or a strict split of the double into two weak singles. The latter is why a released double with repairs running requires a new calculation.

## Why the whole exterior square appears

In the twelve-word experiment put one lower and one double on different sites. All full swaps have amplitude one. Define $T(i,j)$ for $i<j$ by placing the lower at $i$, double at $j$, minus the reverse placement, normalized by $\sqrt2$. This describes a sector for analysis. Each actual input starts sharp.

* When a bond has one occupied end, its odd exchange moves that label with off-diagonal entry $-J/2$. Reordering the two indices gives the exterior sign.
* With two occupied ends the swap reverses the word order, so its odd cost is $J$. This equals the two one-body diagonal contributions. With two empty ends all contributions vanish.
* The joint electric price equals the sum of the two single prices minus $1/4$. The common AB opening is counted only once.

Hence $H T=T(h^{(1)}+h^{(2)}-I/4)$ on the exterior square. The [test](test_charge_spectrum.py) checks every entry in twelfths. For any dwell the transfer amplitude in this sector is the corresponding two by two minor of the single transfer times $e^{it/4}$. It also checks all 36 transfers at three dwells. A control halves only the gain for two occupied ends. All single records survive, while the joint price changes by $-J/2$ at each placement containing B. The prediction tests contact dynamics.

## What the counters read

Use the [clock filter](NEUTRAL_EXCHANGE.md) with $2^{22}$ positive flags. The settings come from a preliminary scan. The simulation includes every rejected trial and checks that the sine of the angle to one line is below $10^{-10}$. The least successful joint setting accepts about 0.00045 of attempts. No parity projection prepares the input.

At each retained line draw six independent binary frequencies.

1. Choose a contact uniformly and measure its odd exchange. Repeat after a phase $\pi X$, where $X=-n_A+n_C+n_D$. Call the rates $a,b$. Each hop changes $X$ by one. The swap of the two occupied ends leaves $X$ fixed.
2. On another bank score a click with probability $V$ from the three sharp field readings. Its frequency $f$ gives the field part. The energy relative to the declared opening is $3Ja+f$.
3. Apply phase $\pi X/2$ on fresh copies. On each oriented bond apply $(I+iS)/\sqrt2$ and score the right occupation minus the left. For zero score flip a fair coin. Write $q_i$ for the three positive frequencies.

A real stationary line has gain $C(1-\cos p)$ at phase $pX$ and current $C\sin p$ since only hops change $X$. Thus $C=3J(b-a)/2$ from work and $C=J(\sum_i q_i-3/2)$ from the independent half swaps. A common total impulse shared by $n$ stocks uses $X/n$ and gives inertia $n^2/C$ in action times neutral exposure per squared junction pitch.

Use the measured work slopes of singles $i<j$ to predict the joint current by addition. Add their energies and subtract $1/4$. Sort by the predicted energies before opening the joint records. At both gains the order in zero-based line indices is 01, 02, 12, 03, 13, 23. The last three joint lines have negative slopes. Keep all six.

| Gain | Lowest lower inertia | Lowest double inertia | Lowest odd joint inertia |
| --- | ---: | ---: | ---: |
| 1 | 1.6937–1.6949 | 1.6938–1.6950 | 5.2563–5.2589 |
| 1/2 | 4.8556–4.8600 | 4.8555–4.8599 | 10.4929–10.4981 |

On two further banks retain AB without reading the label order. Each selected joint line gives unit probability of an odd AB swap to counting resolution. Recording the load at A first reduces this to one half while leaving both charges in place. The exchange sign requires coherence between two distinguishable arrangements. This restricts what can be inferred even from an exact fit to free fermion motion on a graph.

The simulation uses $2^{32}$ retained copies per counter and seed 79044661257998. For 192 counters Hoeffding gives simultaneous 99% frequency radius $r=2^{-14}+10^{-9}$ including rounding and the line selection allowance. The energy radius is $(3J+1)r$ and either slope radius is $3Jr$. Add the three errors for a joint forecast. The inertia table inverts the current intervals. It covers counting for the declared replica apparatus. The prices contain no independent cost of bringing the first stock from a supplier. They do not measure an absolute energy above vacancy.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.charge_spectrum"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_charge_spectrum.py
~~~
