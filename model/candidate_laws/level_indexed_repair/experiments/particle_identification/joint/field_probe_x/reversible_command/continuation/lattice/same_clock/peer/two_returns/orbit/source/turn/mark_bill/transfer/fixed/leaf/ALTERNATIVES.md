# Which alternatives could carry the phase?

**2a · Level-indexed repair v0.1.** The [one-payment experiment](README.md) gives a sharp restriction on a proposed two-path interpretation. If changing Y’s setting acts only as a relative phase, that phase must change by half a turn. **The two paths cannot then be the two answers P has already recorded.** This conclusion uses the observed pairs and the conditional argument below. It does not assume that the apparatus realizes a phase gate.

## Keep P’s earlier record

Use the same two openings on each placement and the same extra issue from P to F. Write $B_t$ for the yes/no answer at intake $t$. The [direct reader](alternatives.py) finds

$$B_{37}=B_{41}=B_{45}=B_{49}$$

on every selected copy, including both controls. Intake 45 precedes the possible early grant. At either placement, after P pays once the ordered pairs $(B_{49},B_{55})$ are

| Y setting | First opening | Second opening |
|---|---|---|
| Late | 10 | 01 |
| Early | 11 | 00 |

Both marginal frequencies are one half under equal admission. The distributions of the pairs have disjoint support. Their total variation distance is one. Even within **each** value of $B_{45}$ the distance stays one. Hence keeping earlier information removes the apparent uncertainty of the first answer and preserves the contrast of the second. With zero or four extra issues, the pairs are 11 and 01 for either setting and the distance falls to zero.

## A finite bound with arbitrary retained memory

Consider a proposed description with a common density matrix $\rho$ just before the setting, two complementary orthogonal projections $Q_0,Q_1$ and relative operation $Q_0+e^{i\theta}Q_1$. Require the same subsequent instrument in both cases, including P's one payment. All memory may be kept. Each final record $z$ has a positive effect $E_z$, with $\sum_z E_z=I$. Include both of P's answers. A separate instruction to change the detector with the setting would violate this hypothesis.

Set $a_z=\mathrm{tr}(E_z Q_0\rho Q_0)$ and $b_z=\mathrm{tr}(E_z Q_1\rho Q_1)$. These are the contributions from the two paths in a test that removes their coherence. Their sums add to one. By Cauchy–Schwarz on the matrices $\sqrt{E_z}Q_i\sqrt\rho$, the interference term in a probability has the form $2\mathrm{Re}(e^{i\theta}c_z)$ with $|c_z|\le\sqrt{a_z b_z}$. Thus the total variation distance between the two settings obeys

$$
V\le 2|\sin(\theta/2)|\sum_z\sqrt{a_z b_z}
\le |\sin(\theta/2)|.
$$

For a perfect contrast, $\theta=\pi$ modulo a full turn and $a_z=b_z$ **for every record**. This follows by summing $(\sqrt{a_z}-\sqrt{b_z})^2$. Both path populations are one half even for the preparations conditioned on $B_{45}$, if the same hypotheses hold in each preparation. This is a test of the proposed description. The initial two-opening census alone gives no such conditional population measurement.

A sharp path label in $B_{49}$ would make $a_z$ or $b_z$ vanish for each $z$, contradicting the observed contrast. If a path label is retained in the earlier book, include it in $z$ and the same argument applies. With imperfect contrast, let $\epsilon$ be the probability of guessing the wrong path from $z$ in the coherence-removed test. Grouping by the guessed label and applying Cauchy–Schwarz to the correct and wrong contributions gives

$$V\le 2\sqrt{\epsilon(1-\epsilon)}.$$

If each setting's pair distribution has total variation error at most $\delta$, the observed perfect separation requires $2\sqrt{\epsilon(1-\epsilon)}\ge 1-2\delta$. For example, a 90 percent reliable path label limits the contrast to 0.6.

## What would decide the interpretation?

The measured pairs admit a classical account. Keep $B_{45}$ and a bit recording Y’s early extra issue. Under the one-payment test copy $B_{45}$ on early and invert it on late. The [payment calculation](check.py) gives the bit an observable origin. They also admit a conditional two-path description. Keep the same earlier bit, prepare a separate equal superposition, change its relative sign on early, then measure in the sum and difference basis. Copy on a difference and invert on a sum. This construction supplies the superposition and detector. It fits this table alone.

A discriminator needs an independent preparation of each proposed path with the same subsequent operation. With the indicated weights, suppressing coherence alone must make the path unreadable from the recorded pair. A reliable label on those copies would exclude that proposal by the bound. Changing the grant schedule is insufficient unless its action on the isolated paths and retained memory is checked. In particular the current Y apparatus communicates the setting through an actual extra issue. It has yet to establish a relative phase on independently identified paths.

Run `python3 -IBS alternatives.py` here. It reads the archived P words directly, checks the digest and recomputes both marginals, the conditional contrasts and the two controls without the cycle forecast.
