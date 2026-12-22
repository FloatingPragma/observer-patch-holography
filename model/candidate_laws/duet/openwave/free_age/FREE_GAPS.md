# Two clock gaps from one free cancellation

**Home 4 can recover both phase gaps from 0's approval count and its own
last tag.** It needs neither the number of waits nor a scheduled stop.
A separate reading of how readily 4 answers its next question predicts
the gaps. Within the comparison below, even a separately adjusted rate
for each gap cannot rescue a clock that advances on every question.

[Calculation](free_gaps.py) · [Earlier guided stop](../count_phase/README.md)
· [Two frequencies on a return](../DUAL_CLOCK.md)

## 2a · The two reports

On ordinary Duet L0 release opposite signs at 0 and 4 in either order.
Start all reserves at 3, edges blank and everyone else single. Use the
default opening hand at 0 and the upper ray $e_4$ elsewhere. Keep the
free offers through cancellation and the next personal question at 4.
The signs stay home until the stop. This comparison gives a record
of a prepared stationary clock. The opening supplies coherence across
three scores. A [free launch from a sharp score](FREE_STOP.md) is a separate test.

Home 0 reports its **total approvals K**, including the last contact and
approvals when a partner waits. Home 4 reports the setting and its own
phase tag at cancellation. Keep the work operation in place but sum over
the answers. For each terminal setting $b$, let $Y_{kbj}$ be the
conditional probability of tag $j$ given $K=k$ and $b$.

The second instrument uses the approval probability on 4's first
personal question and the five approval probabilities on its first
question after cancellation sorted by its last tag. It does not need
the distribution of tags by age. The same simulated releases could
supply both readings. Here the inputs are **calculated probabilities**.

## 1 · Why every release has a clock reading

Until cancellation no sign can pay to move or to turn against a single.
No face or empty payment releases work. The only possible turn on
either sign is the terminal one. Every question at 0 has probability
$26/165$ of being a load offer to 4. At 4 the upper response remains
$d=.9764098273$ through any earlier replies. Thus every ready answer
at 0 stops with probability $h=26d/165=.1538585182$ independent of the
hand at 0. The setting is fair. All three approval rates at 0 are
positive, so $K$ is geometric on the positive integers. The terminal
pair leaves two singles, one stable writing and prices 3.5 at both ends.

Let $p_i$ be the ready probability at 0 in component $i$. The opening
uses scores $0,1,\gamma$ with $\gamma=(3+\sqrt5)/2$. Allow each pair
$i,j$ relative phase factors $A_{ij}$ on approval and $W_{ij}$ on wait
of unit modulus. Assume constant diagonal filters until the fixed
terminal operation, with no use of the count in that operation.

Sum any number of waits before one approval. For the product
$\bar v_i v_j$ the multiplier is

$$
 z_{ij}=\frac{\sqrt{p_i p_j}\,A_{ij}}
 {1-\sqrt{(1-p_i)(1-p_j)}\,W_{ij}} .
$$

The diagonal multipliers are one. The common probability
$h(1-h)^{k-1}/2$ for the age and setting cancels on conditioning.
Consequently $Y_{kbj}$ is a constant plus a real combination of
$z_{ij}^k$ and their conjugates. This integrates every intervening
offer and wait. No unseen duration is assigned to proposal order.

## 2a · Recover the frequencies without the detector coefficients

Use the two settings as the two entries of each vector. For tag 1
only the lower pair contributes an oscillation because the native turn
preserves the two blocks. Subtract the value at $k$ from that at
$k+5$ to remove the constant. Call that vector $y(k)$ and use $m=2$.
For the upper comparison instead take $y(k)=Y_{k,:,0}-Y_{k,:,3}$ and
$m=4$. The subtraction leaves only the two cross-block coherences.
The unread work detector multiplies their coefficients by
$(2\sqrt{22}+2)/15$.

Build two square matrices $H_s$, $s=0,1$, by stacking the two settings
of $y(1+s+5a+5b)$ in block row $a=0,\ldots,m/2-1$ and column
$b=0,\ldots,m-1$. This requires only the ages
1, 2, 6, 7, 11, 12, 16, 17, 21 and 22. Even the last one occurs
with probability above .00230 per setting.

For a sum of $m$ modes, $H_s=L\,\mathrm{diag}(z_j^s)R$ by factoring
each power into row and column terms. The script encloses the
native $H_0$ for each reading with interval port matrices and verifies
$\|I-B H_0\|_\infty<10^{-8}$ for a numerical inverse $B$. Both
factor matrices are therefore invertible. The eigenvalues of
$H_0^{-1}H_1$ are the **one-step** multipliers, without a fifth-root
choice. The absolute angles retain the usual conjugation and
whole-turn ambiguities.

| Scores compared | Absolute phase per approval | Modulus |
| --- | ---: | ---: |
| 0 and 1 | .062500000 | .996601437 |
| 1 and $\gamma$ | .101127124 | .979854864 |
| 0 and $\gamma$ | .163627124 | .960719862 |

Using the inferred modes and seven of the ten age bins to recover
coefficients predicts the 90 probabilities at nine further ages to
within $2\times10^{-11}$ in the numerical calculation. For instance,
at 20 approvals and setting 1, tag 3 has probability .387643. Counting
all questions at the same angular rates instead predicts .368087.

## 2b · An independent price comparison

At 4, tags 1 and 2 leave a sharp middle score. Tag 4 leaves the
upper score. Tags 0 and 3 leave equal populations on ground and upper.
The next personal question has price 3.5 before any action, even
if other homes have exchanged work in the meantime. With $r_j$ the
next ready probability following tag $j$, the three rates there are

$$
 p'_0=2r_0-r_4,\qquad p'_1=r_1,\qquad p'_\gamma=r_4.
$$

The readings give $r_0=r_3=.8749457144$, $r_1=r_2=.8553453273$,
$r_4=.9463688551$. The shared stop paid a half to each end.
The upper response before and after therefore gives an inverse price
$2\log(d/r_4)=.0625$ per whole unit. Under the common exponential
response and the same sharp calibration at 0 and 4,
$p_i=p'_i d/r_4$. Under Duet's phase convention the three absolute
log ratios $|\log(p'_i/p'_j)|$ predict the measured angles on the
principal branch. The lower gap corresponds to one work unit.

Every pair has the sharp upper bound

$$
 |z_{ij}|\le\frac{\sqrt{p_i p_j}}
 {1-\sqrt{(1-p_i)(1-p_j)}} .
$$

The native observations saturate all three bounds because waits
have positive real amplitudes. This fixes the assignment by decreasing
modulus. No other pair can supply the largest one, then none remaining
can supply the second largest. Equality requires $W_{ij}=1$ in each
case. An all-question clock has $A_{ij}=W_{ij}$ and would remove the
observed nonzero angles. This discrimination holds for exact probabilities
with these admission rates and fixed terminal measurements. A detector
with an extra count-dependent memory is outside the comparison.

The shared readings still allow a local oscillator. They give neither
an independent rest energy of an individual sign nor a calibration of
proper time. The script checks supported native histories, including
both signs and all work outcomes of the receiving hand. It does not
estimate finite-sample precision.

Run from the RER root with the checkout on the Python import path.

~~~sh
python -m model.candidate_laws.duet.openwave.free_age.free_gaps
~~~
