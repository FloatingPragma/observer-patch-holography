# A clock comparison across a moving sign

**An extra face question at 0 changes the probability of a ready
answer at 2, two transfers later, even when nobody reports the
extra answer.** A separate stationary clock calibration predicts
what happens when some ticks move to the other side of 0→1.
The sign starts with no relative phase.

[Calculation](through.py) · [One local tick](ONE_TICK.md) ·
[Price calibration](SPENDING.md) · [Earlier sharp launch](../MOVING_DIAL.md)

## 2a · Three crossings with minimum funding

On [Duet L0](../../SPEC.md) place a double at 6, a vacancy at
13, singles elsewhere and blank edges. Repeat with the signs
reversed. Use nine reserve halves at 6, seven each at 0, 1 and
2, six elsewhere. Each blank crossing spends two halves. These
six spare halves are the minimum for three such crossings
without intervening funding. Prepare the [thermal triplet](THERMAL.md)
at 6 and upper hands $e_4$ elsewhere. This supplies a mixture
with weights proportional to $(1,e^{-1/16},e^{-1/16})$ on the
lower scores.

Match 6→0→1→2 by the shared payments and load changes.
For each holder require its listed face questions, then the
load setting that moves the sign with both ready. Each receiving
home must have the transfer as its first question. Ignore all
work and tag answers. They measure the other hand, left on a
single behind the carrier. At 2 score a ready reply on its next
question of any kind, including when a partner waits.

| Holder | Reserve halves | Face | Word on its own list | Next move | Setting for double / vacancy |
|---|---:|---:|---|---|---|
| 6 | 9 | 4 | $a$ | 6→0 | 1 / 0 |
| 0 | 8 | 11 | $x$ | 0→1 | 0 / 1 |
| 1 | 7 | 5 | $y$ | 1→2 | 0 / 1 |

R means the holder answered ready, W means wait. Ignore all
other replies on these faces. Every face remains stable. The
other sign at 13 has no spare half and no contact with the moving
sign on this route. Outside questions cannot move it or change
any pending price. No clock order between disjoint questions
is needed.

Score zero on a miss. Call the joint probability divided by
the following address exposure $F_a(x,y)$.

$$
 A=\frac{13}{420}\frac{13}{335}\frac{13}{250}
 \left(\frac{25}{420}\right)^{|a|}
 \left(\frac{25}{335}\right)^{|x|}
 \left(\frac{25}{250}\right)^{|y|}.
$$

In 1200 lottery slots a specified face has 25, a directed load
setting 13. The pending homes are initially 6, 0, 1 and 2.
Remove the holder after each move. The successive weights touching
a pending home are 420, 335 and 250. Only the current holder
among those homes is on the selected face. This allows all
other offers to be summed out. The success weights remain in
$F$, including both approvals at every move.

## What the stationary calibration predicts

Start with $a=R$. At 0 contrast one additional face with no
additional face. Define

$$
 D(x,y)=F_R(xR,y)+F_R(xW,y)-F_R(x,y),\qquad
 G_{ij}=D(R^i,R^j).
$$

The [single-tick reading](ONE_TICK.md) gives rates $p',q'$ at
seven halves and phase magnitude $\theta=.0625$. Write $s$ for
the [ratio of the paid and blocked rates](SPENDING.md), about
1.031743. At eight halves the exponential price law then gives
$p=p'/s,\ q=q'/s$.

An ignored face preserves each diagonal score block. Subtracting
no face removes those terms. Only coherence between ground and
the excited plane contributes. Each extra R at 0 multiplies
these two complex conjugate contributions by
$\sqrt{pq}\exp(\pm i\theta)$. The 0→1 turn preserves the
two score spaces. The other two turns mix them. All three have
angle $-\pi/6$ on the double and $+\pi/6$ on the vacancy,
at ports 0, 1 and 0 respectively. Since the middle turn
commutes with the score filters, moving an R across it multiplies
the response by $s$ if the travelling comparison keeps the same
phase convention.

Use only $G_{00}$ and $G_{10}$ from each moving preparation.
Predict

$$
 G_{20}=2\sqrt{pq}\cos\theta\,G_{10}-pqG_{00},\qquad
 G_{ij}=s^jG_{i+j,0}.
$$

| Contrast in millionths | Double | Vacancy |
|---|---:|---:|
| $G_{00}$ input | 1.586939 | −.830829 |
| $G_{10}$ input | 1.356091 | −.558738 |
| $G_{20}$ | 1.150439 | −.359741 |
| $G_{01}$ | 1.399138 | −.576474 |
| $G_{11}$ | 1.186958 | −.371160 |
| $G_{02}$ | 1.224636 | −.382942 |

For a second ignored question, this time at 1, the prediction is

$$
 D(\varnothing,R)+D(\varnothing,W)-G_{00}
 =sG_{10}+\left(\sqrt{(1-p')(1-q')}-1\right)G_{00}.
$$

This gives .079735 and .114288 millionths. All predictions agree
with the direct probabilities within $10^{-17}$ in the original
contrast units. The $j>0$ comparisons use new words. The
$G_{20}$ calculation shares a word with $G_{10}$.

## What could fail

* Omit the preparatory face at 6. The first ready filter on
  the thermal mixture gives a multiple of identity. The first
  turn cannot create coherence from it. Every $G$ vanishes.
  Selecting W instead of R at 6 gives the negative of every
  $G$ with its full selection weight. Keeping both restores the
  thermal input.
* Erase only the cross terms at 0→1. All six contrasts vanish
  because the middle turn keeps them separate from populations.
* Reverse the ready phase at 1 alone, including the departure
  answer. The residual $G_{01}-sG_{10}$ becomes −.191321 and
  −.209465 millionths respectively. The two altered filters are
  sensitivity controls outside the native experiment.

The checker compares 48 words per sign against the native
instrument. One positive branch represents discarded replies
whose effects stay behind the carrier. It separately encloses
the response using 160-bit ball arithmetic. The comparison
allows $10^{-18}$ error on each input contrast, $10^{-14}$ on
the stationary rates and angle and $10^{-20}$ on each spending
rate. These are numerical uncertainties. Joint hit probabilities
range from about $1.58\times10^{-11}$ to $2.46\times10^{-5}$.
No sample at this precision is claimed.

**Scope for OW-02, OW-03 and OW-30.** The contribution to the
last answer survives a change of carrier home. A detector that
keeps only populations at the middle crossing loses it. A
portable oscillator or a classical memory with suitable updates
could still fit. The [rest-frequency implication](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
assumes a mass, a frame and a plane wave. An independent
[inertia comparison](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395),
proper time and a spatial wavelength of this same excitation
remain open.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.through
~~~
