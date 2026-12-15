# Two local returns resolve the two source changes

**H can detect a change even when every unprobed reading on GHI stays
fixed.** F can do the same on BFA. Together their two ratios predict
the changes in G's and B's [switch readings](../row_26/matched_sources.md).
The first possible returns remain at H12 and F14.

[Predicted frequencies and bounds](echo_survey.json) ·
[Calculation](echo_survey.py) · [Independent branch replay](test_echo_survey.py)

## 2a · What the senders count

Use the [nine-holder preparation](../row_26/nested_screen.md) with
\(t=(t_1,t_3)\) on the two measured directions \(Y_1,Y_3\),
\(|t_1|+|t_3|\le1/16\). This is a simulated follow-up to Level 202,
`level202-r3000`, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use fresh copies per question, fixed exterior and equal charges. Keep
the five recurring layers DG, GH, GI with BC, CD with BF, DE with AB.
Count continuing records including waits from the release just before DG.

| Launch at 0 | Outbound turns | Local ray test | Return turns | Sender reads |
|---|---|---|---|---|
| H | GH2, GI3 | I3 | GI8, GH12 | H12 |
| F | BF4, AB5 | A5 | AB10, BF14 | F14 |

* In preparation leave the sender alone or [flip one ray](singlet_tag.md)
  P with six booked pulses. Keep its correlations.
* At the indicated relay leave it alone or record a sharp binary answer
  along P or the orthogonal conjugate ray at the opposite port. Preserve
  coherence within each answer. Supply this detector, alignment, and a slot
  between visits without changing subsequent turns. Keep every trial.
* At the sender ask for P. For either relay setting j take the change
  on flipping the sender **minus** that same change with an idle relay.
  Call this contrast \(E_j\). Six terminal frequencies per link suffice.

The relay bit is also a held test. On the flipped arm its pass probability
is \(1/3-3\Delta w/10\) for P and \(1/3+3\Delta w/20\) for the opposite ray.
Here \(\Delta w\) is the local change from the reference. For the return,
pool the two branches. A nonselective sharp ray test is exactly the equal
mixture of identity and a phase flip, since only cross terms between the
two outcomes disappear. The calculation uses this identity on 1,680
balanced words. The independent check sums the separate projected
branches. These settings probe colour directions, as in the
[station survey](../../research/paired_ends/paid/STATIONS.md). Replacing
the sender in that survey would leave the first pair behind it uniform
on these arms. A one-way [single-pulse profile](singlet_phase.md) by
itself has a fixed angular factor.

## Recovering both changes without a common gain

At either end take the ratio of parallel to orthogonal contrasts and
divide by that ratio at zero drive. A multiplicative factor per link
and preparation cancels, as does a separate stable factor per setting.
Offsets additive in sender and relay choices cancel in the contrast.
A setting-dependent drift across preparations can spoil this.

| Source line, low → high | H ratio | F ratio |
|---|---:|---:|
| Both switch changes equal | 1.14064 → .85922 | 1.08308 → .91842 |
| Opposite | 1.10089 → .90047 | 1.01200 → .98819 |
| GHI switch alone | 1.11350 → .88751 | 1.03443 → .96614 |
| BFA switch alone | .93535 → 1.06636 | 1.04811 → .95121 |

The reader uses the fixed preparation family and the turn law. In the
[receipt](echo_survey.json), divide each row of `mixed_slopes` by its
own `mixed_reference`. Denote the resulting two rows at end i by
\(u_i,v_i\). Linearity gives the observed ratio
\(c_i=(1+u_i t)/(1+v_i t)\). Solve
\[
 (u_i-c_i v_i)t=c_i-1
\]
at both ends and apply the independently calculated
[switch matrix](../row_26/matched_sources.json). No odd answer or relay
bit enters the inversion. One ratio leaves a line through an interior
point. Two are sufficient across this family.

All ideal contrast magnitudes exceed .00261. The affine factors stay
positive, so the four dial corners bound each ratio. Enlarge both ranges
by .003 per reading. The inverse system's coefficient determinant is
below −4.82 throughout, by separate affinity and the four box corners.
The maximum absolute row sum of the inverse also occurs at a corner.
For each choice of signs in a row sum the result is separately a ratio
of affine functions with denominator of fixed sign. The residual on
the true drive is \((1+v_i t)\delta c_i\) up to sign. Thus errors of
.003 in each ratio cost less than .0033 in either dial and .000227 in
either predicted switch probability per arm. The opposite switch changes
are ±.0009257 between arms. Add errors on any held measurement separately.

A sufficient condition for the ratio tolerance is relative error .0006
per contrast including the reference. The largest ratio is below 1.177,
and \(1.177[(1.0006/.9994)^2-1]<.003\). At unit gains absolute error
\(3.9\times10^{-7}\) per raw probability suffices by summing four errors.
No such trial precision has been established.

## 2b · What identifies a return?

No effect of the relay operation can reach the sender earlier. I and A
wait until their next contact, then G or B must meet the sender. Delaying
the relay test until **after** that next contact kills both contrasts at
the indicated return. As a control, test the relay at launch, before it
can have received anything. Already at H7 and F9 the parallel contrasts
at zero drive are −.003816 and −.005108. Thus a nonzero joint response
alone would not certify an outbound receipt.

On the GHI-only line the unprobed BFA triple is exactly uniform at every
stop, yet F's return changes. The converse holds for H. The longer trials
can sample correlations outside the local triple under the same contact
schedule. The two ratios therefore test a shared source on this family
and exclude a description using just the local unprobed marginal.
They supply no independently calibrated optical mirror, proper delay,
spatial bearing, boundary area or gravitational strength.

## 2b · Can these returns force an area?

**Even with exact gains and every relay orientation, both senders can
record the same probabilities while the two entropy responses vary
independently.** Keep the apparatus, turns and clocks fixed. Allow the
first m sweep harmonics \(Y_j\) of the [same preparation](../row_26/matched_sources.md),
with \(\sum|t_j|\le1/16\). Each traceless Hermitian part has norm at
most two. Before division by 42 the reference exceeds \(I/6\) on its
support and the change has norm at most \(1/8\). These are supplied
stationary preparations. The exact calculation verifies unchanged
unprobed pairs at every layer and real cycle changes \(-2\Delta w\)
at both triples throughout each sweep.

Each row below uses **both** links on separate copies. For the raw
probabilities the sender reads P after its idle or flipped launch.
The relay is idle or makes any one sharp ray test, with its bit pooled.
Earlier reads are alternative terminal samples on fresh copies.

| Records retained | m | Rank | With G and B switches |
|---|---:|---:|---:|
| Two ratios at reference | 4 | 2 | 4 |
| All raw terminal passes at H12 and F14 | 12 | 10 | 12 |
| All such passes through H12 and F14 | 14 | 12 | 14 |

Three overlaps suffice to compute the entire scan. Choose coordinates
with \(P=|0\rangle\langle0|\) and relay ray
\((\sqrt x,\sqrt{1-x},0)\) by common rotation invariance. The pooled
operation is quadratic in the relay projector. Flipping the sign of
coordinate 1 leaves the reading invariant, so only even powers of the
off-diagonal entry contribute. The pass probability is quadratic at
most in x. The code evaluates \(x=0,1,1/2\), using two additional colour
inventories at the last node. That node is an interpolation device.
The test independently replays another registered port in all
\(3^9\) words. Earlier, H2 and F4 see uniform pairs at their first
contacts. H7 and F9 cannot yet see the relay choice. Each contributes
only one more row, the flipped launch. Waits add none.

The [receipt](echo_survey.json) gives two exact directions per row
under `controls`. The first row uses ratio derivatives. Equal fractional
changes in numerator and denominator preserve each ratio exactly on
the tested lines. Raw probabilities are affine, so the other two
kernels preserve the full listed data exactly. For example, changing
the first `through_return` direction from −1/16 to +1/16 gives
\(\Delta w_G=-.00003200944\) and \(\Delta w_B=-.00007048908\).
Absolute switch errors below .000016 per arm resolve both signs.
Two distinct interior references along that line also give identical
raw records under every common additional small drive. The relay
bits taken separately **do** see the change, as predicted above.

If the whole areas and volumes were functions solely of these sender
data, they would be constant on each invisible line. Then the
[fixed-volume requirement](../row_26/matched_sources.md)
\(\eta\,dA=k\,dw\) fails at the uniform reference for either nonzero
entropy gain, provided those variations are admitted. Under the
stronger absolute [class-area hypothesis](../row_26/class_screen.md)
the same example predicts **increases** in the
[independently surveyed exit fractions](../row_26/interface_exits.md)
of .0000114151 for H to I and .0000251376 for F to A. The change is
\(-k\Delta w/(2Z_1)\) with \(k=3\ln(3)/10\), \(Z_1=2\ln(2)/3\).
A derivative law alone gives only the corresponding slopes.

Such crossings require independent region membership and calibrated
coverage. The colour turns supply neither. This test leaves open a
restriction on physical variations, other final analysers, joint
histories retaining the relay bit, later visits and independent surveys.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.echo_survey`
from the repository root.
