# Can a single release give a fair tie?

**1 · Primary.** On the Level 1 link 0–16 every one of the twenty labelled odd-total inputs retains its original load order under [completed repair](../../FOUNDATIONS.md#seams). The observers can test two different follow-ups. Both use fresh copies, fixed exterior per trial and reciprocal flux. The [receipt](ties.json) verifies the deposited link registration and reports calculated probabilities for new preparations. The bounds range over the isolated link's integer bias parameter. An entire sphere with prescribed compensating stocks can restrict that set further.

## 2a · One unmonitored visit

Let 0 report outward flux E, let j be the right charge minus the left in thirds, and put
`d=j(2E+j)/216`, `g=π/4`, `w²=g²+d²`. After one [release](../../SPEC.md#the-local-comparison), have 16 report changed order with probability p. On fresh copies measure the minus sign of the **full reciprocal exchange** S with probability o. Starting in the sharp original order, the amplitudes up to common phase are `(cos w + i d sinc w, i g sinc w)`. Thus

    p = g² sinc² w,       o = ½ − d p/g,       sinc w = sin(w)/w.

On [g,π], sinc decreases strictly since the derivative of sin w − w cos w is w sin w. Beyond π, p ≤ 1/16. Hence p = ½ exactly when j = 0 or 2E = −j. Only the two upper–vacancy orders qualify among the twenty. All ten double–single orders lie outside the release domain. One granted whole swap moves them with certainty.

For a charged single beside a vacancy, |j| is odd and the least |d| is |j|/216. The following minima over integer E compare with the fair sharp mixture, whose (p,o) is (½,½).

| Single | Minimum absolute placement gap | Minimum larger gap across p and o |
|---|---:|---:|
| colour | 0.0000037283346773 | 0.002947291784 |
| lower | 0.0000335542187935 | 0.008841347914 |

Both minima occur at the nearest integers to −j/2. For the second column of errors, at every other bias |d| is at least three times as large. Even minimizing over arbitrary p gives `max(|p−½|,|o−½|) ≥ |d|/[2(g+|d|)]`, above the displayed minima. [Tests](test_ties.py) enclose the extrema with 128-bit intervals. Absolute errors of 0.001 per probability give disjoint error boxes with both readings. Placement alone needs errors below half its gap, e.g. 0.000001 for colour. Keep the bias fixed across the two readings. Opposite detunings can cancel the sign difference when pooled.

For the upper, neither first reading separates these alternatives. Append **one** unmonitored visit before the terminal placement measurement. Two free visits give swap probability 1, while the fair sharp mixture followed by a visit gives ½. Errors below ¼ separate these predictions. These are requirements on probabilities, without a claim about sample size.

## 2a · One supplied sign instrument

Immediately after primary repair, **instead of** releasing, grant a joint projective measurement `Pσ=(I+σS)/2` for σ=±1. S swaps both labels and takes E to E+j. Its square is identity. On double–single inputs the proposal requires coherent access to the granted exchange, which a classical swap request alone does not implement. If L is the event that 0 holds the extra unit, SLS=I−L on odd totals. Consequently

    Pσ L Pσ = Pσ/2,        Σσ Pσ ρ Pσ = (ρ + SρS)/2.

Thus even conditional on either sign of positive probability, the placement is fair for **every** odd input. Discarding the sign gives the same channel as a fair random whole swap. See [TieCost.lean](TieCost.lean), parity and channel. For a sharp start each sign has probability ½. Reread immediately and the sign repeats with certainty. Insert a sharp placement reading on that orbit and the second sign is fair. Insert one free visit instead, where allowed, and the flip probability is `d² sinc² w`. The swapped-order probability after that visit conditional on σ is `½−σdp/g`. These are different experiments on fresh copies.

**Electric accounting.** For either sign on a sharp start, the mean change of E²/108 is d. At E=0 the cost is j²/216, including 2/27 for double–colour. It can be negative at other biases. Multiply by six for [bridge work units](../../SPEC.md#switching-contacts). On a releasable pair the active exchange term changes by −σg, zero on average. In contrast one free visit changes the electric and exchange terms by 2dp and −2dp. The sign operation needs an external instrument with its own energy account. Neither this diagnostic nor the [independent-bit controller](../../FOUNDATIONS.md#a-comparison-that-restores-fair-ties) changes FT-SEAM or the registered law.

From the repository root, run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.repair_comparison.ties` for the [calculation](ties.py).
