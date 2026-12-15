# Does a moving excess fit on the surveyed positions?

**One excess score passes from 291 to 290 to 481 to 483.** If it is a positive, causally transported amount centred on each reported position, the unit-speed calibration forces its shape to translate exactly for those three visits. Among all 5,113 enrolled positions only a point at the indicated holder can do that. This placement fails even the four-frequency entropy test. Permitting intermediate locations changes the answer.

[Ordered outcomes](moving_source.json) · [Replay](moving_source.py) · [Checks](test_moving_source.py) · [Finite transfer lemma](TranslatedCentre.lean) · [Height inequality](CentredProfile.lean) · [Constructive comparison](survey_kernel.md)

## 2a · Which excess moves?

Use the [bend comparison](bend_action.md) on 288–291–290–481–483–480, indexed 0…5. Release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use fresh equal-charge launches with fixed exterior. Count continuing records including waits. Start before B on 01,23,45. A visits 12,34. The detector settings and the launches below are supplied follow-ups on this guide.

Prepare one marker among five identical other colours. Write |j⟩ for its position at j. With U=BAB after dropping the common electric phase take

    v = U†|5⟩,      |±⟩ = (|0⟩ ± v)/√2.

Compare plus less minus on matched trials. At the chosen stop measure the [27 ordered labels](exterior_balance.md) of 123 or 432 with the actual next matching. Use separate copies for all six ordered means and active prices. The observer at 290 uses the first triple and 481 the second. On the first four stops every adjacent pair marginal agrees across the launches.

| Stop | Next | Holder with the entire +1/2 change | Change on 123 | Change on 432 |
|---:|---|---:|---:|---:|
| 0 | B | 291 | 0 | 0 |
| 1 | A | 290 | +1/2 | 0 |
| 2 | B | 481 | 0 | +1/2 |
| 3 | A | 483 | 0 | 0 |

**Structural check.** In increasing holder order only the triple centred at the changed site has a marginal difference. Its only nonzero entries connect the two outer marker positions, with upper entry (−1+i)/4 and its conjugate. This follows directly by the three turns on the two kets. It gives changes −1/6, (1−√3)/12, (1+√3)/12, 0 in the four increasing score frequencies. Reversing the order of the two links of the detector gives zero mean change. [The receipt](moving_source.json) includes the resolved labels through count five, multiplied by 10¹⁰. Its axes are stop, region and label.

For an independent entropy test use a faithful stationary reference with label probabilities proportional to exp(−βq) at both cuts. Change the preparation in the direction |+⟩⟨+|−|−⟩⟨−|. For example, the [survey reference](survey_kernel.md) allows both signs with amplitude 1/300000 from its uniform reserve. Alternatively compare derivatives of the two ordinary mixtures toward + and − at zero added fraction. The 27-label entropy derivatives differ by **β/2 at 290 at count one and at 481 at count two**. They vanish at the other stops through count three on these two registers. The [test](test_survey_kernel.py) computes them using independently propagated frequencies. This does not assert that all triple comparisons are Gibbs.

**A positivity control.** The sign of a difference is important. At count five the same contrast gives −1/4 at 481. [The full speed test](signal_speed.md) bounds the motion of each whole positive score separately and constructs a positive excess relative to a stationary preparation over the selected visits. The hypotheses below test that finite path. They do not follow just because the total difference is positive.

## 2b · What a causal transport reading would require

Take the [independently reconstructed chart](../row_27/folded_guide.md) as a Euclidean ruler, common calibrated duration one per visit, speed limit one and radius one about 290 and 481. Only the three steps 12,23,34 are used. Those distances are all one. Identify a score unit with π/8 of energy, and apply the [flat ball kernel](regional_scale.md) to the changing amount at fixed geometry. This is an explicit finite identification to be tested. Corrections to the leading kernel must be counted as errors.

Suppose the **excess** has a nonnegative distribution of constant integral, with centroid at the stated holder, and a transport between successive distributions moving no part farther than 1+δ. Normalize to unit integral. For one measured step d, |d|=1, let X,Y be the random offsets about the two successive holders in that transport. Since both means vanish,

    1 + E|Y−X|² = E|d+Y−X|² ≤ (1+δ)².

Therefore at δ=0 every positive part keeps the same offset. The [finite proof](TranslatedCentre.lean) needs only the same mean projection along the step. A bound on the mean length alone would not suffice for this error estimate. No symmetry of the profile or assumption of identical shapes on different holders was made.

### Can the pulse be supported entirely on surveyed positions?

For each participant position p form X=p−position(290). At each of 291,481,483 ask whether there is any participant within .031 in each chart coordinate of that holder plus X. The [integer comparison](moving_source.py) checks all 5,113 offsets, with 287, 34 and then **one** candidate left. That one is X=0. The signed chart grid, its residual bound and rational brackets on the two pilot scales give coordinate error below 2×10⁻⁷ including rounding. The test pads each four-coordinate difference by 8×10⁻⁷. An independent nearest-neighbour check uses the corrected 10⁻¹⁵ grid with floating pilot lengths before rounding to the 10⁻⁷ search grid.

At unit speed, support only at participant positions therefore forces the point assignment. At the centre the kernel would require β=π²/8. Even [the weaker histogram limit](regional_labels.md) excludes β≥1.220592.

For imperfect timing write B=(1+δ)²−1. Glue the three successive couplings by conditioning on their shared positions. Relative to the second stop the three mean square offset differences are bounded by B, B, 4B, using the squared triangle bound over the last two steps. Every nonzero offset at 290 then costs at least .031² in their sum. Even at δ=10⁻⁷ its probability is below .00125. The unit kernel consequently requires β≥(1−.00125)π²/8>1.220592 at zero coefficient error. This is a required calibration accuracy, with no claim that the record clocks have supplied it.

### What if the excess can occupy positions between holders?

Keep the exact speed calibration. Allow arbitrary positive offsets, with t=|X|²≤1 and height inside the full survey slab. Write X=(x,y,z) about the moving holder. The chart gives −.489≤z≤.2122. Let a,b be the [pilot lengths](../row_27/folded_guide.md), and put

    u=ax+by,      h=−bx+ay,       v=ax−by.

The zero entropy slopes require zero nonnegative kernel weight on the other centre at stops 1 and 2 and on both centres at stops 0 and 3. Four of these comparisons suffice. The relative displacements are ±(a,b), (−a,b) and (0,2b). Almost surely

    2|u| ≤ t,       2v ≤ t,       −4by ≤ t+4b²−1.

Using v=(a²−b²)u−2ab h gives −h≤.56t−u/2≤.81t. For t≥1/2 and u≤0 the last comparison and y=bu+ah give −h≤.68t+u/2. With t=u²+h²+z² these imply

    (11/40)t ≤ z²+h/3.

For instance, if h≤0 and t≥1/2, then −h+|u|/2≤.68t. Multiply |u|≤t/2 by |u| and −h≤.68t by −h to bound u²+h²−h/3. If t≤1/2 use the .81 bound instead. For h≥0 separate h above or below 33t/40. [Lean](CentredProfile.lean) checks the inequalities and finite averaging. The rational constants follow from the two exact pilot lengths.

Taking expectations and using the centroid condition gives E t≤(40/11) .489 × .2122 < .37734. But the centred reading requires **E t=1−8β/π²**. The full stationary [triple Gibbs upper bound](regional_scale.md) would require E t>.53098. Thus even asymmetry about the site cannot rescue a full thermal triple within these hypotheses. The score-label reference in the [two-height construction](survey_kernel.md) needs much less spread.

**Finite tolerance at the earlier β=π²/20.** Suppose each required coefficient, measured as the entropy slope divided by (π²/8) times the total score change of 1/2, has absolute error at most ε. On the four nominal zeros let g be the largest of their nonnegative pointwise kernels. Then E g≤4ε. Replace x,y by t/(t+g) times themselves, keeping t fixed by increasing z², using zero at the origin. This restores the three inequalities since 4b²−1>0. The increase in z² is at most 2g. If h<0, the original relaxed inequalities give −h≤.81(t+g), so the increase in h is at most .81g. The weaker pointwise bound t≤4z²+4h/3 now holds for the original offsets with additive error at most 10g. Hence .6−ε≤4×.489×.2122+40ε. At least one normalized discrepancy exceeds .0045. This concerns kernel and response errors at exact unit travel, separately from the speed-error test above.

The conclusion concerns centring, positivity, support and a clock-and-length assignment together. The comparison does not rule out different effective regions, signed work terms or stress away from the holder population.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.moving_source"
.venv/bin/python -B -m pytest -q --pyargs "$p.test_moving_source" "$p.test_signal_speed"
~~~
