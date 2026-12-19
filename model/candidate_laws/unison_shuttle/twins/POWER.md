# Can the final electric reading account for the work difference?

**The terminal comparison alone is inconclusive.** A second
analysis using the shared errors of work and terminal energy
bounds the mean difference still to be explained from below by
**0.34** action units. This is a conditional limit on the same
paired histories. It does not establish where that energy went.

[First plan](END.md) · [Reader](end.py) · [Measurements](end.json)
· [Independent check](test_end.py) · [Follow-up](JOINT.md)
· [Joint reader](joint.py) · [Limits](joint.json) · [Independent check](test_joint.py)

## 2a · Last readings of the two branches

Use [the same sixteen neutral starts](README.md). The
receivers at 0 and 79 can assign one energy to the central
electric component at the end of each history. Count active
writes at each origin with reference step $\pi/(6\log 3)$.
Each branch ends on its own last active close. Gauss balance
gives identical gradient energies within a pair. The remaining
41 orthonormal cycle components have energy $\|e\|^2/12$
in the [work convention](../cycles/METHOD.md).

The direct instrument is the last close. The combined instrument
uses the last twelve electric cuts. Start with a next opening
average of variance three, propagate with measured transfers
and the intervening loop signal, and combine by inverse variance
with the next electric reading. The twelfth reading uses the
last close. In an eigenmode of $BB^T$ with eigenvalue $d$,
the prediction variance from the preceding variance $p$ is
$q=p+(39/25)d$. The updated variance is $3q/(3+q)$. This
calculation uses eleven increments and no nonterminal close.

Let $p$ now be the variance after the last update and $v$
its largest value over modes. The estimate has covariance
$p$ with the terminal close. Give the direct close weight
$\sqrt{(v-p)/(3-p)}$ and the estimate the complementary weight.
This retains the mean and gives every mode variance
$v=1.53148$ to rounding. The [batch calculation](test_end.py)
checks all 23 readings per mode independently.

Divide each sum of squared readings by its variance. Across
the sixteen arms of each direction the result has a noncentral
chi-square distribution on 656 degrees of freedom, with
noncentrality equal to the noiseless squared norm divided by
that variance. Invert for the true mean energy. The common
opening blank gives a two-sided probability of 0.129.
The first comparison spends $0.01/12$ per tail on four
powers and two work contrasts. Interval subtraction gives
the following simultaneous 99% limits under the calibration.

| More transfers less fewer | Estimate | Lower | Upper |
|---|---:|---:|---:|
| Terminal energy, direct | 1.73 | −2.50 | 5.45 |
| Terminal energy, combined | 0.87 | −1.64 | 3.37 |
| Transfer-first work less combined energy | 3.64 | −1.07 | 8.36 |
| Midpoint work less combined energy | 3.99 | −0.45 | 8.42 |

## 2a · Joint uncertainty on the same meters

A follow-up asks directly about work less energy. The errors
of these quantities overlap. Treat the measured work contrast
as a linear statistic and the measured energy contrast as a
signed quadratic statistic. This uses a separate 1% budget
for the two prices. It adds no histories.

Stack the 1,312 combined terminal readings in $x=e+\sqrt v\,g$
where $g$ is standard normal. Let $S$ be diagonal with sign
positive for the branch with more transfers, negative for its
partner. Each arm uses only its last twelve cuts, after the
shared first close, so the terminal errors are independent.
Put $b=1/(12\cdot16)$. The estimate is
$\widehat w-bx^TSx$. Since $\mathrm{tr}(S)=0$, the common
power bias cancels.

For each price set $c=\mathrm{Cov}(x,\widehat w)/v$. Project
the work error on the terminal errors. Its independent Gaussian
remainder $r$ has variance
$s^2=\mathrm{Var}(\widehat w)-v\|c\|^2$. Include the shared
first loop covariance in the work variance. The estimation
error relative to $w-be^TSe$ is

$$
r+\sqrt v(c-2bSe)^Tg-bv g^TSg.
$$

Let $D=1312$ and put
$V=s^2+v\|c-2bSe\|^2+2D(bv)^2$.
For $0<\lambda<1/(2bv)$, the log moment generating function
of this error is at most
$\lambda^2V/[2(1-2bv\lambda)]$. Indeed, completing each
Gaussian square bounds the linear contribution by replacing
its denominator with $1-2bv\lambda$. For the determinant
term, centre using zero trace and apply
$-\log(1-u)-u\le u^2/[2(1-|u|)]$ to each signed eigenvalue
$u=\pm 2bv\lambda$. Exponential Markov with
$\lambda=\sqrt{2t/V}/(1+2bv\sqrt{2t/V})$ bounds the chance
of an error above $\sqrt{2Vt}+2bvt$ by $e^{-t}$.

Take $t=\log(400)$. Invert the noncentral chi-square statistic
$\|c-2bSx\|^2/(4b^2v)$ for an upper bound on its noncentrality
$\|c-2bSe\|^2/(4b^2v)$, allowing probability 0.0025.
Substitute this upper bound in $V$. The threshold is increasing
in $V$. Failure requires either an underestimate of $V$ or
an error above the threshold at the fixed true $V$. The
union bound requires no independence between these tests.

| Price | Estimated residual | One-sided allowance | Lower limit |
|---|---:|---:|---:|
| Transfer first | 3.6440 | 3.3039 | 0.3401 |
| Midpoint | 3.9869 | 3.0698 | 0.9171 |

## 2b · Which energy is left open?

The bounds apply simultaneously to both endpoints and hence
to a fixed common convex combination. They concern the difference
between arms, averaged across the sixteen starts. They allow
uncertainty in the sign of the terminal power contrast itself.
They say that the energy assigned to this electric component
at settlement cannot explain the full difference in work.
Other components, potential energy and the [nonlinear balance
remainder](../exchange/README.md) have separate roles. There
is no direct measurement here of energy crossing a distant
surface, neutral matter left behind or universal coupling to
geometry.
