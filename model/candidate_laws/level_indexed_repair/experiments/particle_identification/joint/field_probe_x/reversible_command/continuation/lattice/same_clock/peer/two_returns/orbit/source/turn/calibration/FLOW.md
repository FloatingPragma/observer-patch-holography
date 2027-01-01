# Can the two readings be phases of one clock?

**2a and 2b · Same [paid turns](../README.md), level-indexed repair v0.1.** P and F can separate an ordinary advance from the response to an extra payment. Treating the two readings as fixed frequencies of one elapsed time fails an exact test at both placements. A common clock with a separately measured change caused by the payment fits.

## What we take from Emad Mostaque

* His [criterion for an answer determined by records](https://github.com/emad-ii/tfp/blob/38712be438c93e6f91ec6fb443898ebe425bacd3/proof/Edition/RelationalMethod.lean#L11-L96) gives the [two comparisons that remove the count ambiguities](README.md). The answer depends on which receipts the observers keep.
* In [RelativeFlow, split and decoded](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/RelativeFlow.lean#L92-L150), a particular matrix transported between two times gives two terms with phases at frequencies $5/2$ and $3/2$ of one lag. His [recovery theorem](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/RelativeFlow.lean#L193-L203) separates them from the signal and its derivative at a **known** lag. It assumes the lag we seek to calibrate. The useful idea is to identify two different responses and invert them together. Below we use a finite payment response in place of a time derivative.
* His [construction from measured joint probabilities and projectors](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/HorizonFlow.lean#L321-L340) implements evolution on his [covered local observables](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/HorizonFlow.lean#L440-L488). Its single-frequency terms acquire phases from log probability differences. Using this as a clock here would require identifying the joint projections, the probability law and their action on the measured responses. Intake totals alone supply none of that calibration.

We use Mostaque's statements with their hypotheses. The following tests of proposed identifications with OPH are ours. They do not require or establish his physical model.

A [further test on these books](modular/JOINT.md) uses the payer at P and the Y registration at H as well as intake totals. It gives the reference proportions of the installed hand on two restrictions and an incompatible pair with identical marginal odds.

## Separating two advances

Use the original 16 active and 16 passive releases with both [door arrangements](../../../../PLAN.md). Each stable window supplies five P totals and one selected Y receipt bit from F. Infer the slow and fast positions independently at each start. No intervening count, opening choice or command list enters that inference.

For ordinary gap $n$ and $j$ complete extra triples, the two changes in eighths of a cycle obey

$$\Delta x=n+j,\qquad \Delta y=2n+j\pmod 8.$$

The determinant is $-1$, invertible even modulo eight. The unique combination with unit ordinary response and zero payment response is $\Delta y-\Delta x$. The other combination $2\Delta x-\Delta y$ gives the number of extra triples. Thus **one ordinary reference and one measured correction** suffice in this domain. This determines counts modulo eight. The [whole-cycle control](README.md#what-resolves-a-whole-missing-cycle) shows why the qualification matters.

The [replay](read.py) takes two starts per stage, P intakes $25+12k$ and $26+12k$ for $0\le k\le 8$. All 4,896 within-release pairs agree with P's H receipts and the difference of H's P receipts and P's H receipts, reduced modulo eight. They share records. The 32 histories supply the comparison.

| Starts on P's book | Slow advance | Fast advance | Ordinary gap mod 8 | Extra triples mod 8 |
|---|---:|---:|---:|---:|
| 25 to 26 on either release | 1 | 2 | 1 | 0 |
| 25 to 37, passive | 4 | 0 | 4 | 0 |
| 25 to 37, active | 5 | 1 | 4 | 1 |

## A prediction for the fourth entry

Suppose both positions are exact phases with fixed angular frequencies of the same real clock, including across the command. Each interval may have any elapsed duration. Each phase may wind any whole number of times. The two displacement vectors, lifted to real numbers in eighths, must be collinear.

On **each active history**, take the first and third rows. If the last fast increment is $r$, collinearity requires

$$(1+8a)(r+8d)-(2+8b)(5+8c)=0$$

for integers $a,b,c,d$. Reducing modulo eight predicts $r=2$. Every active history gives **1**. The passive row passes. The distinction survives arbitrary choices of origin. A payment that changes the phase directly, a change of frequency, or a readout mixing several terms falls outside this argument.

**Resolution matters.** These are exact, discrete comparisons of positions determined by receipts. With unbounded winding, continuous phases can come arbitrarily close. For instance take rates $1$ and $2+8N$ in eighths per unit and durations $1$ and $5-1/(2+8N)$. Only the second slow advance misses, by an amount tending to zero. For Mostaque's specific frequency ratio the margin is positive. Even allowing a swap and either orientation, the nearest multiple of eight to $3\cdot5\pm5\cdot1$ or $5\cdot5\pm3\cdot1$ is at least two units away. At least one of those two increments must err by $2/(3+5)$ eighths, or **1/32 of a cycle**, if identified with the two separate factors.

## A test of the mixed signal on the passive copies

Allow a fixed real-linear reading of Mostaque's [two-term signal](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/RelativeFlow.lean#L135-L150), plus a baseline and any nuisance repeating every four ordinary intakes. Fix the reference event. For the other event use his [central observer angle](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/Settling.lean#L39-L62), $\arctan(\sinh(H_{\rm dS}\tau))$, with fixed parameter $H_{\rm dS}$ and ordered clock readings $\tau$. The resulting lag $u$ is monotone in a strip of width $\pi$. No equal gaps are assumed.

At P take every fourth intake from 25 through 88. In each passive release, three of the four choices of starting offset give 16 totals alternating between two integers one apart. The four-periodic term is constant on this subsequence. Error strictly below half a receipt would force 15 distinct crossings of the midpoint. After subtracting the midpoint the proposed response is a real trigonometric polynomial of degree at most five in $u/2$. Multiplication by $z^5$ for $z=\exp(iu/2)$ gives a polynomial of degree at most ten. The strip keeps the crossings distinct in $z$. The zero polynomial cannot alternate. This rules out that direct reading even for irregularly spaced observations. With unrestricted lag the alternating subsequence alone fits a midpoint plus or minus $\frac12\cos(3u/2)$ at $u_k=2\pi k/3$.

A calibration of proper duration still needs an independently identified timing response that transfers across changes in traffic. A common rescaling of all durations with inverse rescaling of the frequencies leaves these records unchanged.
