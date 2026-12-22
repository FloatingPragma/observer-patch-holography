# A destination can bias the apparent force

**In Folio an unbiased departure can appear directed if the observer
keeps only the paths that later reach one side.** A control that
changes the target sign while keeping *every* launch gives exactly
the same path up to the first marked receipt.

[Matched trials](RELEASE.md) · [Calculations](release.py) ·
[Mode and priority checks](test_release.py) · [Ruler proposal](../GEOMETRY.md)

## 2a · The comparison before contact

Begin at 0:6 and stop at the first receipt on any holder of tab 2
or 10. The [three openings](RELEASE.md) differ only on these marked
tabs. At each earlier step one ordinary positive holder has priority.
Its local count and random stream match in the three experiments.
A refusal leaves it in place. On approval it draws the same one of
twelve destinations. Induct until the first marked arrival, including
the final sender's question and choice. This proves agreement of
the active words and path, including delays, for every matched draw
sequence reaching the cut. The target account in the receipt and
the opening reports are allowed to differ. No comparison requires a
global time coordinate. The result also survives reversing the tie
rule because there is never a tie between ordinary positive holders
on this prefix.

Each row of the contact list has three destinations one tab lower,
six on the same tab, and three one tab higher. A payment changes the
tab by $-1,0,+1$ with probabilities $1/4,1/2,1/4$, independently of
earlier movement and waiting. The observer can read these changes
without assigning a physical length to the tab separation.

Write $i=t-2$ for tab $t$. Let $h_i$ be the probability of exiting
through tab 10 and $m_i$ the mean number of remaining payments.
Both endpoints absorb this comparison. On $1\le i\le7$,

$$
4h_i=h_{i-1}+2h_i+h_{i+1},\qquad
4m_i=4+m_{i-1}+2m_i+m_{i+1}.
$$

With $h_0=0,h_8=1,m_0=m_8=0$, the unique solutions are $h_i=i/8$
and $m_i=2i(8-i)$. From tab 6 either side has probability one half
and the mean is 32 payments. In the 256 releases 121 reached 10
first. The observed mean was 33.40 with standard error 1.76.

An observer retaining only exits on 10 reweights first-step
probabilities by $h_{4+\Delta}/h_4$. This predicts a positive
first step on average, $1/8$ of a tab. No directional force enters.

| Sample | Predicted first step down, same, up | Measured counts |
|---|---|---|
| All trials | 1/4, 1/2, 1/4 | 76, 123, 57 |
| Exited on 10 | 3/16, 8/16, 5/16 | 27, 56, 38 |

Even the counts on unselected releases fluctuate. They give a mean
step of −.074 with sampling standard error .044 under the symmetric
rule. The sharper sign comparison is the paired one. Every path
matches across all three target settings up to the cut. This excludes
a response to those hidden target changes on that reader. It leaves a
different effective distance law, velocity calibration and collective
response open.

## 2b · What do the clocks measure?

Before a visit with $k$ earlier payments at this holder let
$U=1+k/144$. Keep $X,Y,W$ as defined in the [release](RELEASE.md).
Conditional on the paid route, their respective means per visit are
$1/U,U^2,U^4$ under independent answers. The cut depends only on the
paid route. Thus the sums of $UX$, $Y/U^2$ and $W/U^4$ each predict
the same mean payment count of 32. Use each holder's own $k$ before
summing. Observed means were 33.379, 33.346 and 33.354, each with
standard error about 1.76. The estimates share words. The comparison
calibrates costs of visits. It gives no independent time in flight.

One can also count every word at a funded holder and ask what the
tab does on that very word. Its probability of payment is $U^{-4}$.
On the clock counting only first-pair approvals the probability at
such an observation is $U^{-2}$. In both cases, a nonpayment leaves
the tab unchanged. Write $p$ for the applicable probability. Conditional
on the earlier local history the step has mean zero, variance $p/2$
and Fourier factor

$$
E[\exp(i\theta\Delta)]=1-p\sin^2(\theta/2).
$$

Consequently the inverse squares of the two proposed ruler factors
$U^2$ and $U$ already occur in a description by unbiased diffusion
on a fixed set of contacts. Distinguishing physical geometry needs
an additional measurement, for example a directed signal with an
independently calibrated duration.

## 1 · A check on the moving mode

On a payment the factor is $\cos^2(\theta/2)$. Even and odd tab
numbers become equiprobable in one payment. The twelve Fourier modes
on the uncut tab cycle have real factors between zero and one.
These are single-step predictions. Conditioning on later survival
would change the result.

For all 240 holders let $A$ be the three-neighbour home adjacency
and $R$ the cyclic shift of the tabs. From [the contact construction](../candidate.py)
the six same-tab destinations are two-hop neighbours excluding the
three returns. The other six are the adjacent homes at either adjacent
tab. The paid transition matrix is

$$
P=\big((A^2-3I)\otimes I+A\otimes(R+R^{-1})\big)/12.
$$

The absence of duplicate destinations is checked in the construction.
For a home eigenvalue $\xi$, the factor is
$(\xi^2-3+2\xi\cos\theta)/12\ge-1/3$ by completing the square.
Killing the walk at the deficit restricts this real symmetric matrix
to a principal submatrix. The lower bound survives by the quadratic
form, and the largest eigenvalue is less than one by eventual
absorption on this finite graph. An alternating component decays
by at least a factor of three per payment. The paid position records
therefore supply no freely propagating complex phase of a massive
mode in this linear reading. This result concerns the single-unit
occupancy probabilities. It makes no exclusion for a phase detector
on other combinations of records.
