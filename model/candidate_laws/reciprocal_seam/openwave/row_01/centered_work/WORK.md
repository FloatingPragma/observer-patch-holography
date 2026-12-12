# Which transfers can hide behind unknown work costs?

**Three settings test the registered two-product conversion. Five suffice even
for an unknown finite mixture of signed transfers.** In both cases observers
need the measured work lists at each setting. They need no labels or pairing
of individual readings between settings. They can allow each outcome a
different unknown cost, provided that cost does not respond to the control.

The [centred test](README.md) is smaller when the field account can be read
on its own. The extra settings answer a different question about unknown
contributions to the meter. These comparisons detect the response of the
[electric write](../../../SPEC.md#electric-seams). They do not establish a
physical law requiring one response over another.

[Design](SCOPE.md) · [Exact calculation](no_label.py) · [Work lists](no_label.json)
· [Tests](test_no_label.py) · [Real-number proofs](Work.lean)

## What changes at the source

Observers 25 and 66 use the 80-owner [prepared chart](README.md) from
release 20261203-electric-seams-v1. The calculation checks the receipt hashes
and reads the same Level 1 material columns. At each setting $t=0,1,2,3,4$
add $t$ units of oriented circulation on face 2 and use separate copies
for withholding, exchanging the parent and repairing. This changes the
link opening by $t$ while keeping all outward sums fixed. The observers
combine the records on the entire sphere to obtain the registered field
work $W$. Propagate one free step as a check of the meter. No branch
uses the value of the field to select its stock, probability or transfer.

| Added circulation | Withhold | Parent exchange | Four repair readings, grouped |
|---:|---:|---:|---|
| 0 | 17/18 | 7/9 | 2 × 17/18, 2 × 7/9 |
| 1 | 1 | 7/6 | 2 × 1, 2 × 7/6 |
| 2 | 29/18 | 19/9 | 2 × 29/18, 2 × 19/9 |
| 3 | 25/9 | 65/18 | 2 × 25/9, 2 × 65/18 |
| 4 | 9/2 | 17/3 | 2 × 9/2, 2 × 17/3 |

The openings are supplied. These are exact calculations, not five
historical trials. All entries are in the units of the [field meter](../../row_14/sealed_transfer/README.md).
With this meter the individual lists settle the comparison directly.
On separate copies we also rescale all readings by $-11/3$, add 13 to
the idle reading, −5 to the parent, and different fixed offsets 2, 5, −1,
7 to the four repair branches. Rotate the displayed order at each setting.
Neither result below changes. These are detector controls only.

## The field identity and the role of a work balance

For transfer $j$ from the double to the vacancy the oriented source
field changes by $-j$. Expanding the full quadratic form gives
$18\,\Delta W=j^2-Xj$, with $X=2E_s-h(CB)_s$ for source edge $s$.
The nonzero parent $d$ therefore costs zero exactly at $X=d$. For
$u+v=d$, either product then costs $-uv/18$. Thus one zero field cost
there forces $uv=0$. The [Lean proof](Work.lean) allows every real sign
and magnitude. It also gives two limits.

* A constant contribution $uv/18$ from the rest of the apparatus cancels
  the change in the field on **both** branches at the centred setting.
  A nonnegative such cost is possible even for halves. The [separate
  material balance](../../row_02/README.md#which-energies-can-balance-a-complete-primary-repair)
  leaves a strict collar price free. That classification of the material
  operation does not fix the price of the coupled operation.
* At fixed opening the mean field work of two equiprobable complementary
  shares exceeds the work for equal halves by $(u-v)^2/72$. Minimizing
  this field work cannot select the two observed endpoints. A
  setting-independent extra price cannot seal the total at every
  opening either. The work of any nonzero transfer has a nonzero slope.

## Removing all fixed costs

Write $I(t)$ for the idle reading, $P(t)$ for the parent and $S_i(t)$ for
repair outcome $i$. The observed control difference $P-I$ must have a
nonzero constant step $G$. Divide the signed transfer $j_i$ by the
measured nonzero parent $d$ to define $x_i$. The field identity gives

$$
 S_i-I = a_i+G x_i t, \qquad S_i-P=b_i+G(x_i-1)t .
$$

The constants include all fixed offsets. The common opening energy
cancels, even when it varies quadratically. This argument needs a
common gain and fixed probabilities $p_i>0$ on the support. It imposes
no charge grid. Compute $R_i=(S_i-I)(S_i-P)$ from each reported work,
then average at the given setting. Write $\Delta f(t)=f(t+1)-f(t)$.

1. On a fixed complementary pair $u,v$, the leading coefficient of
   $R_i$ is the same for every coin and either order. Three readings
   of its mean give
   $\Delta^2\langle R\rangle(0)/(2G^2)=-uv/d^2$.
   This vanishes precisely for a whole transfer and zero. More
   generally this signed test works if every share lies in $[0,1]$,
   since $x_i(x_i-1)$ then has just one sign. Two settings can fail.
   At settings 0 and 1 the pairs of lines $(0,2t-1)$ and $(t-1,t)$
   give the same two lists, one pair whole and the other halves.
2. With arbitrary signed shares, square **before** averaging. The
   [checked implication](Work.lean) is

$$
 H=\frac{\Delta^4\langle R^2\rangle(0)}{24G^4}
 =\sum_i p_i[x_i(x_i-1)]^2.
$$

Every term is nonnegative. Thus $H=0$ precisely when every transfer
with positive probability is zero or the entire parent. The upper
bound on the total probability of all half transfers is $16H$.
For example, one part in a million at half gives $H=1/16000000$
when every other outcome is whole. This is an exact control with a
specified probability, not statistical sensitivity claimed from a
million measurements. With measurement error, a certified upper bound
on $H$ must include calibration and moment uncertainties. A finite
sample with no observed halves cannot prove impossibility.

| Calculation | Three-setting result | Five-setting result |
|---|---:|---:|
| Registered | 0 | 0 |
| Quarters | −3/16 | 9/256 |
| Thirds | −2/9 | 4/81 |
| Halves | −1/4 | 1/16 |
| −½ and 3/2 | 3/4 | 9/16 |
| Mixture below | 0 | 3/16 |

## Why four settings can fail even with the complete lists

Take any four settings $t_1,\ldots,t_4$ and controls with slopes zero
and two. For every subset $A$ define the line
$L_A(t)=(|A|-1)t-\sum_{i\in A}t_i$. Give each of the eight odd subsets
equal weight in one menu, and each of the eight even subsets equal
weight in another. At $t_i$ toggling membership of $i$ pairs equal
readings between menus. The entire lists agree, including multiplicities.
The odd menu has only slopes 0 and 2. Six of the even menu's slopes
are 1, one is −1 and one is 3. Complement pairs in either menu have
slopes summing to two. All costs can be made nonnegative by adding
a sufficiently large common constant to the intercepts.

This proves minimality only for arbitrary finite signed mixtures with
unknown fixed costs and unlabelled lists. It does not describe one
registered two-product service. That service uses the smaller test.

If the mixture may change with the setting, one can select just the
line $t-k$ at setting $k$. If the extra cost can itself vary linearly,
a half transfer with added slope $+1$ or $-1$ looks like an endpoint.
The [controls](no_label.json) demonstrate both failures. Checking
the parent slope alone cannot remove either assumption.

From RER with its Python environment and a sibling Collider checkout

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.centered_work
.venv/bin/python -B -m "$m.no_label"
.venv/bin/python -B -m unittest "$m.test_no_label"
(cd Lean && lake env lean -j 2 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/centered_work/Work.lean)
~~~
