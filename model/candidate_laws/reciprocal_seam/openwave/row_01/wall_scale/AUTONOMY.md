# Does a reversible opening have to leave the field cost unchanged?

**No.** In this example the field loses 3/64 on every outcome and the
written collar gains exactly that much. A coherent second application
restores everything. The example tests whether autonomy, detailed balance
or a complete cycle would force the [equal-price reading](README.md).
It supplies a different charge assignment, a collar energy and a
reversible completion on one five-dimensional space. None of these
choices is inferred from a measured energy in the archive.

## One opening on a bridge

On Level 4, observers 483 and 482 share gateway 1 on both sides.
Removing it separates 483, 480, 481, 290, 291 and 288. The archived
comparison at dependency rank 3 was quiet. Prepare a **new copy**.

| Stock | Owners |
| --- | --- |
| Double | 482 |
| Colour singles | 480, 481, 290, 401, 494, 403, 489, 400, 402 |
| U | 291, 288 |
| V | 406, 491 |
| Vacancies | All others, including 483 |

Only 483–482 can open. Keep the material write of the
[Collider column](../../row_02/electron_weighing/conjugate_reference/native.json)
for vacancy and double. At each private coin, UV has amplitude +½ and
VU has amplitude −½. Both record contrast −2. On the deployed table
483 reads changes 0 and −3 respectively. Vary only the responses of
U and V to $u=-3t$ and $v=-3(1-t)$.

The total charge is $9+2u+2v-3=0$ for all real $t$. Prepare the
balanced gradient for each assignment. The outward reading at 483
towards 482 is the small side's total $f=3-6t$. A bridge has no face
circulation, so changing it by $j$ costs
$[(f+j)^2-f^2]/36$ in the [c4 convention](../../../SPEC.md#declared-construction).
No radiation is needed. Thus

$$
\Delta W_U=t(5t-2)/4,\qquad
\Delta W_V=-(t-1)(3t-1)/4,\qquad
\Delta W_U-\Delta W_V=(1-2t)(1-4t)/4.
$$

Assume zero net change of the two stock energies, a common
nonnegative collar energy above blank, and exact balance in each
outcome. Equal field changes require halves or quarters in this
orientation. Halves cost +1/16 on each outcome. Quarters change the
bridge from 3/2 to ±3/4, releasing 3/64 on both. Thus this supplied
energy model selects **quarters** on this preparation. The deployed
split instead gives 0 and −1/4. No claim of a physical collar price
follows. The [additive energy audit](../../row_02/README.md#which-energies-can-balance-a-complete-primary-repair)
leaves its calibration open.

## Coherent return and a control

Take blank $b$ and the four orthogonal written words including their
fields. Let $\beta$ be their normalized signed sum with the amplitudes
above. Then $J=I-(b-\beta)(b-\beta)^*$ exchanges $b$ and $\beta$ and
fixes the orthogonal complement. At quarters, with collar cost 3/64,
the diagonal sum $H_0$ of stock, field and collar energies is constant
on these five words. The time-independent generator
$H_0+\pi(I-J)/2$ implements $J$ up to common phase at unit duration
in chosen units. Two periods restore the preparation. This is a
supplied continuous evolution, with no identification of that duration
with an observer tick. Copying a branch during the cycle can spoil the
return. On separate measured runs the transition matrix $|J_{ij}|^2$
is symmetric and stochastic, hence detailed-balanced for uniform weights.

Move just the colour at 480 to vacant 0. The same sole opening is
available, but $f$ decreases by one. Each branch cost changes by
$-j/18$. A fixed stock and collar budget covering both backgrounds
would force both shifts to vanish, contradicting their sum −3.
The example only claims conservation on the stated five words.

OPH's [rate theorem](../../../../../../paper/screen_microphysics_and_observer_synchronization.tex#L3024-L3052)
and [cycle criterion](../../../../../../Lean/Thermodynamics/KolmogorovCriterion.lean)
apply to reversible equilibrium rates. The [first-law identity](../../../../../../Lean/Thermodynamics/FirstLawIdentity.lean)
requires identification of the energy being measured. Neither makes
the bridge term separately conserved during a material write.

## Replay

Release `20261203-electric-seams-v1`, Level 4, seed 2026120113, run
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [exact check](test_autonomy.py) reads the pinned local sphere and
the saved Collider column. From RER use the Python standard library.

~~~sh
python3 -B -S model/candidate_laws/reciprocal_seam/openwave/row_01/wall_scale/test_autonomy.py
~~~
