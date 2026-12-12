# Does the order of the field and exchange pulses matter?

**Yes.** Applying the exchange on all nine open bonds and then the c4 field gives survival 0.200369 after 8,192 inspections. It eventually loses every input. Two alternating groups of contacts recover an exact confined line at **$1/4$ per unit of calibrated time** on complete periods. A short local measurement distinguishes both schedules from the simultaneous release.

[Release and counter](frame_split.py) · [Independent replay](test_frame_split.py) · [Simultaneous comparison](FRAME_ESCAPE.md)

## Bookings

Use the [same charged entrance](FRAME_SHARP.md) at observer 10 on a replica of Level 4, seed 2026120113 of `20261203-electric-seams-v1`. Manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observer 9 checks the exit from 11 after every six matched comparisons on 10's continuing clock. The release starts with the aligned sharp lower at 10. The same calculation applies at all thirty entrances by their measured cut energies. These counter records are simulations on the commissioned arms.

Number the guide positions 0 through 8 and the exit 9. Bond $j<8$ joins $j$ and $j+1$. Bond 8 joins 1 to the exit. In a split round activate bonds $S$ at gain $J$, then apply one field step. With $L_S$ the graph Laplacian on those bonds, the relative operator above parked is

$$
U_S=D\exp(-iJ L_S/6),\qquad
D=\exp[-i\,\mathrm{diag}(-9,-30,-27,-30,-27,-30,-27,-30,-9,-45)/108].
$$

This uses the [declared c4 electric phase](../../../SPEC.md#declared-construction) on a tree. The material rotations, release order, continuing clocks and exit reader are supplied. A pulse containing adjacent bonds requires their joint exchange generator. A primary repair does not run this schedule.

| Schedule | Ordered groups per period | Gain | No click after 8,192 inspections |
|---|---|---:|---:|
| Simultaneous field and exchange | [Single generator](FRAME_ESCAPE.md) | 1 | 0.200000000 |
| All then field | All | 1 | 0.200368790 |
| Disjoint pairs | 0246, 1357, 8 | 1 | 0.000227512 |
| Disjoint pairs, equal exposure per bond | 0246, 1357, 8 | 3 | $1.904\times10^{-37}$ |
| Alternating stars | 01458, 2367 | 2 | 0.200000000 |

Each digit denotes one bond. Each comma advances the clock by one comparison. Gain times the fraction of active rounds equals one per bond except in the gain-one disjoint schedule.

## Exact confinement with a field step after each group

Keep only the even amplitudes, in increasing order. Before the first group take the signed vector $(1,-1,1,-1,1)/\sqrt5$ with phases $\exp(-ip/108)$ for
$p=(0,0,0,0,18)$. Each active star sees opposite amplitudes on its two occupied leaves and zero on the centre and the exit. On these leaves its Laplacian acts as identity throughout the pulse. Hence add 36 to their phase numerators, then add the electric numerators to every position. The two rounds give

$$
(0,0,0,0,18)\longrightarrow(27,9,9,9,9)
\longrightarrow(18,18,18,18,36).
$$

The second group also sees the required opposite leaves. The exit stays empty even inside the pulses. The final phase is $-1/6$ over time $2/3$. The entrance has weight $1/5$. On its orthogonal complement the no-click amplitude after 8,192 inspections is below $2\times10^{-20}$. Thus the line is unique even for checks only every sixth round.

The [early and late meter](FRAME_SHARP.md) still gives the same confined phase on even additional delays. Starting each period at group 01458, the sharp entrance acquires $-1/4$ radian over the first round and $+1/12$ over the second. Its signed complex ratio at delay $n$ relative to delay zero is $\exp[-in/12-i(n\bmod 2)/6]$ up to the residual. A single frequency fitted to all integer records misses this alternation. An even-only reading has aliases spaced by $3\pi$ in energy.

## Which schedules lose every input?

Let $P$ remove the exit, let $U$ be the product over six rounds, and write $K=PUP$. For all bonds followed by the field, sharp survival $\|K^m|0\rangle\|^2$ falls to **0.10571310** at $m=2^{42}$ and **0.05577346** at $2^{43}$. Already $\|K^{2^{43}}\|<0.747$, so iteration excludes any permanently confined input. At $2^{49}$ the norm is below $2.4\times10^{-18}$. These large powers are calculated bounds. Reversing the all-bond and field order conjugates the product by $D$ and preserves the exit probabilities from a sharp entrance.

There is a direct obstruction for disjoint pairs when every opening must stay empty. Call the three groups $A,B,C$ in table order. Sample a confined one-period eigenword just after $C$. Its exit and position 1 vanish since the exit is empty before and after a nontrivial $C$ pulse. Only $A$ touches position 0. It shrinks the magnitude there by $|\cos(J/6)|<1$, forcing zero for a unit-modulus eigenvalue. The next $B$ must then receive zero at 2 to leave 1 empty. The eigenword equation gives zero at 2 initially too, forcing the initial 3 to vanish by $A$. Continue along the path. This excludes every permanently confined input since such an invariant subspace would contain an eigenvector. The argument permits arbitrary diagonal phases. For the actual sparser checks the calculated norm is below $1.1\times10^{-23}$ after $2^{25}$ inspections at gain one and $1.3\times10^{-18}$ after $2^{13}$ at gain three.

## A decision without trillions of inspections

On separate copies wait through 8,192 inspections, then take one extra uninspected round of the release. Suspend release. Swap 10 and 11, apply c4, give 11 and 8 the [dressed odd phase](CURRENT.md) $-i$ and apply c4. Score $+1$ at 8, $-1$ at 11 and zero elsewhere, including prior failures. For the unnormalized surviving amplitudes $x$ immediately before the swap, the two splitter inputs are $a=e^{30i/108}x_0$ and $b=e^{27i/108}x_2$. Their probability difference is $2\,\mathrm{Im}(a^* b)$. The final field step preserves both counts.

| Schedule | Expected score | Simulated mean |
|---|---:|---:|
| Simultaneous | +0.002222 | +0.002181 |
| All then field | −0.004452 | −0.004418 |
| Disjoint, gain 1 | +0.00000020 | +0.00000030 |
| Disjoint, gain 3 | below $10^{-36}$ in magnitude | 0 |
| Alternating stars | −0.011075 | −0.011074 |

With $2^{24}$ independent copies per setting and seed 101108, Hoeffding gives simultaneous 99% radius $\sqrt{2\log(1000)/2^{24}}+10^{-10}<0.000908$ including a numerical allowance. The three settings with similar early survival separate on this score. The disjoint pair scores remain tied at this resolution. The result identifies a schedule-dependent activation above parked custody.

## Numerical checks

Use the [integer Taylor series](frame_escape.py) on each realified exponential to degree 96. Check the row-sum bound $R^{97}/97!<1/S$ for the scaled skew generator, $S=2^{220}$. Rounding adds at most 10 units of $1/S$ by the Frobenius bound on the 20 by 20 matrix. For contraction products with errors $e,f$ in those units use $e+f+\lceil ef/S\rceil+10$. For the stars, conjugate by the diagonal twist at position 8 to make the confined projection rational before subtracting it. Repeated squaring and integer square roots enclose the sharp survival and bound operator norm by Frobenius norm. A separate complex replay sums the individual click probabilities through 8,192 inspections and checks the signed scores within $2\times10^{-11}$.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.frame_split
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_split.py
~~~
