# Can a clock still be read when the signal arrives?

[Predictions](INTERLEAVE_PLAN.md) · [Reader](interleave.py) · [Receipt](interleave.json) · [Low-bit follow-up](RESIDUE.md)

**Every ordinary tree reversal spoiled the late phase comparison.** Changing the source preparation preserved it. This tests the same [Hinge](../README.md) field as the [bearing reader](BEARINGS.md), at the same home in a single release. The final law remains open.

## 2a · What the two windows measure

At each of the [nineteen listeners](rings.py), keep the even triples for the displacement. Take the sums of the odd triples separately. On a quiet periodic patch they obey the [range recurrence](RANGE.md). For four such raw sums $w_j$, $0\le j<4$, put $x_j=w_j/9^j$. The characteristic polynomial after this rescaling factors as

$$
\prod_{\sigma=\pm1}(s^2-2c_\sigma s+1),
\qquad c_\sigma=(3+\sigma4\sqrt2)/9.
$$

At $j=1,2$ extract the plus component as

$$
x_j/2+\frac{9\sqrt2}{32}(x_{j-1}+x_{j+1}-2x_j/3).
$$

The minus component is its conjugate over the rationals. Substituting either two-term recurrence verifies both projections. If one pair vanishes so does the other. The sum and difference equations then give all four entries zero. Thus both frequencies are present in every nonzero rational quiet window.

Let $\alpha=\arccos c_+$ and $\beta=\arccos c_-$. Neither unit phase is a root of unity. Otherwise twice its cosine would be an algebraic integer and its norm $-92/81$ would be an integer. The phases lie in distinct quadratic extensions of $\mathbb Q(\sqrt2)$ obtained by adjoining square roots of $-40\pm24\sqrt2$. Both radicands are negative. Their product $64\cdot7$ is no square in the base field. A common positive power would be real and hence $1$ or $-1$, which is impossible. In particular the ratio of the two angles is irrational.

Each nonzero consecutive pair in one band determines an amplitude and a phase since its sine is nonzero. After correcting the raw growth, the advance rotates the pair in quadrature coordinates. Distinct integer advances cannot give proportional windows with positive factor. The reader reduces each raw window by its common divisor and checks shifts zero through eleven. Independently, at fixed instrument gain, the test advances both projections exactly in the quadratic field and restores $9^k$ for a shift of $k$.

## 2b · What could count as elapsed time?

If both bands sampled a **common random duration** in the stated phase convention, agreement of both complex means with the predicted unit phases would force that duration. Each zero mean defect forces agreement almost surely. Irrational frequency ratio leaves a single common time. This is the hypothesis of the [two-frequency theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean). The raw test compares deterministic wave records. It supplies neither that physical model for the phases nor a calibration under motion or a change of source.

Unknown gain has an additional ambiguity. Mix equal offsets $\pm 2\pi/(\alpha+\beta)$ about a target advance. Both phase means acquire the same factor $\cos(2\pi\alpha/(\alpha+\beta))$. It lies strictly between zero and one since $\alpha<\pi/6$ and $\beta>\pi/2$. This mixture passes a direction comparison. It fails the unit-amplitude comparison. As a discrete control the replay mixes each normalized window equally with the preceding one.

## The same even reading with different odd signals

At a triangular range of $n$ steps the even front is at local triple $4n$. The origin window ends at triple 7. A window ending three triples before the observed front should be $2n-5$ paired steps later, one ending three triples after it $2n-2$. The reader sees just the windows. The even front selects the marks and the separate displacement estimate sets the predicted offset.

| Level 5 preparation | Correct before | Disjoint correct before | Correct after | Refused after | Correct across all later windows |
|---|---:|---:|---:|---:|---:|
| Reverse the tree side | 876 | 474 | 0 | 876 | 4,098 of 9,636 |
| Reverse all three signs at the source | 876 | 474 | 876 | 0 | 9,636 of 9,636 |

The first preparation adds a count at both ends. The second endpoint lies one contact nearer in 462 cases and one farther in 414. It can affect the odd stream only from $4n-1$ onwards. The second preparation preserves all votes. The frame change conjugates transport and, viewed back in the original frame, changes the equal launch of three to minus three at just the source. Its normalized even profile survives, and no new odd pulse arrives at these remote receivers. The two preparations gave the correct front on all 876 eligible lines each. All late target windows are disjoint from the initial window. Across the two tests no wrong shift was accepted at either target mark. Fixed-gain matches had the same counts as the direction test. No equal mixture passed the fixed-gain test.

Run `python -m model.candidate_laws.hinge.packet_clock.interleave` from the root. The [receipt](interleave.json) covers pilot 14130226, then the ninety ordinary and ninety changed-frame releases with thirty incoming triples, in the [same digest format](BEARINGS.md#replay). Seed 14130227 sets positive gains. The tests reuse listeners and releases. Changing the preparation cannot restore the first set of lost phases. The [next test](RESIDUE.md) keeps the ordinary two-ended signal.
