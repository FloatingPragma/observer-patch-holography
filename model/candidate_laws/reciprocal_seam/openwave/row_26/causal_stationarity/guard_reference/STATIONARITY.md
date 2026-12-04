# Does the native birth distribution make the shared-record entropy stationary?

**The six owners' sharp opening records have entropy slope \(\log(5)/6\) nats per unit increase in the probability of agreement.** The variation transfers probability between equal-sign and opposite-sign births while preserving the native distribution of openings within each sign class. A reader retaining only the two signs gives slope \(\log(5/6)\). Counting the fivefold single preparation weight as five distinguishable outcomes gives zero. The choice of records therefore changes the physical premise that the entropy calculation could discharge. [Exact opening words and entropy derivatives](stationarity.json)

The source is the radius-3,000 Level 202 camera from release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The two births compare native offsets 1597173349–1597173351 and 1597173354–1597173365. Retain both local strict flags. Each smaller-address end supplies its orientation bit. Observer 0 at offset 1597151118 also receives all six owners' initial sharp loads. In ascending address order it received 202102, a surviving word of weight five with both doubles on the smaller-address ends. The enclosure here is the complete set of earlier services that affect the two local birth readings. [Five contacts and observer 0's journal](CAMERA.md)

## What contributes to the entropy

The complete 729 distinct six-owner load words include twelve that give both births. Under the native independent preparation, those twelve carry 132 of the 117,649 units of weight. For each of 00 and 11 the four load words have weights 1, 5, 5 and 25. For each of 01 and 10 the two load words have weights 5 and 25. Each unit of weight corresponds to one choice in a mathematical refinement with five single slots at each owner. Two sharp load readings that differ only by a slot choice give the same journal entry.

Let \(x\) be the total probability for agreement conditional on both births. Keep equal shares for 00 and 11, and for 01 and 10. The native value is \(x_0=6/11\). If the conditional entropies of the extra observations at fixed sign word are \(H_=,H_{\ne}\), the joint entropy is

\[
H(x)=\log 2-x\log x-(1-x)\log(1-x)+xH_=+(1-x)H_{\ne}.
\]

| Retained outcomes or independent comparison | Conditional entropy difference \(H_=-H_{\ne}\) | \(H'(6/11)\), nats per unit transferred |
|---|---:|---:|
| Two birth signs | 0 | \(\log(5/6)\) |
| Every distinct opening load word, **uniform** within each sign word | \(\log(4/2)\) | \(\log(5/3)\) |
| Every distinct opening load word, **native** proportions within each sign word | \(\log 6-(5/6)\log 5\) | **\(\log(5)/6\)** |
| Every accepted preparation slot distinguishable, native slot weights | \(\log(36/30)\) | 0 |

For the third line, the private guard has weights 1 and 5 on each surviving sign word. Its conditional entropy cancels in the difference. On equal signs the common owner can supply a single or the compatible extreme with weights 5 and 1. On opposite signs the common owner must supply a single. This gives the binary entropy shown in the table. The program independently differentiates directly on the twelve observed words. The second line illustrates the counting reference that would maximize entropy within each observed sign word. Its joint distribution differs from the native observer law even at the same value of \(x\).

At a genuinely fixed proper volume, stationarity of \(S_{\rm rec}+\eta A\) along this variation would require \(\eta\,dA/dx=-\log(5)/6\) if the theorem uses the native six-load entropy. Applying that implication requires a physical region with a surveyed proper volume, its independent proper area, admission of this variation, the boundary convention and the theorem's reference. The finite reweighting specifies a comparison of preparations. The camera establishes the incoming stocks and birth guards. Its 132 weight units cannot certify a recoverable boundary capacity without a reader distinguishing all those units. A gravitational conclusion additionally requires the calibrated stress and coupling on that region. [Finite completion and volume premise](../SELECTED_REFERENCE.md) · [Area and volume test](../BOUNDARY_FIBRES.md)

## An ordered path of earlier guards

This exact extension uses fresh independent preparations on a chain. Two inner endpoints each meet a private outer endpoint in a terminal birth. Before those births, an ordered sweep moves from the left inner endpoint across \(r\) intermediate owners to the right inner endpoint. Each guard reports either its quiet outcome or no outcome at all to the final comparison. Sum over both strict and quiet possibilities at each unread guard. Exterior contacts are absent, or their independence must follow from a complete earlier history. This chain specifies a family of service orders. Only a source with those services and matching boundaries can use the prediction.

Give the initial loads \(0,1,2\) relative weights \(1,q,1\), with \(q=5\) on Reciprocal Seam. Fix the inner left end to start vacant. Every guard touching an inner endpoint before its terminal birth must have been quiet to leave its stock extreme. For \(r=0\) the direct contact gives agreement and disagreement weights 1 and 0. For \(r\ge1\) the first intermediate owner has weights \((l,m,h)=(1,q,0)\) for its three current loads. Comparing it to the next intermediate owner updates these weights as follows.

| Internal guard reading | Weights on the next owner after the contact |
|---|---|
| Quiet retained | \((l+m,\ q(l+m+h),\ m+h)\) |
| Outcome unread | \((l+m,\ q(l+m+h)+l+h,\ m+h)\) |

The added \(l+h\) accounts for an opposing-extreme meeting whose two stocks became single. Every update preserves \(l-h=1\). The right endpoint accepts \(a=l+m\) completions for agreement, \(b=m+h\) for opposition. Thus for **any menu** of quiet or unread internal guards the four orientation weights are \((a,b,b,a)\) with \(a-b=1\). The unconditional denominator is \((q+2)^{r+4}\). Write \(d=a+b\). The conditional sign agreement is \((1+1/d)/2\). On the independent native electric read at the two inner heads each signed transfer has conditional mean \(\pm e/2\) at fixed birth sign. Their covariance is **\(e^2/(4d)\)**. Reversing the direction of one receiver reverses its sign. [Native two-ended electric instrument](CURRENT.md)

For constant guard menus take \(d_0=1\), \(d_1=2q+1\). The two entries \((l+h,m)\) update with first row \((1,2)\) and second row \((q,q)\) for retained quiet, \((q+1,q)\) for unread. Their two-by-two characteristic equations give

\[
\begin{aligned}
d_{r+2}&=(q+1)d_{r+1}+q d_r &&\text{all internal guards quiet},\\
d_{r+2}&=(q+1)d_{r+1}+(q+2)d_r &&\text{all internal guards unread}.
\end{aligned}
\]

For \(q=5\) the unread solution is \(d_r=(3\cdot7^r-(-1)^r)/2\). At two intermediate owners, reporting the internal guard as quiet predicts \(e^2/284\), while leaving it unread predicts \(e^2/292\). At one intermediate owner both give \(e^2/44\). These are exact conditional predictions for the registered chain, before statistical sampling uncertainty in an observed frequency. [Path and entropy implementation](stationarity.py) · [Comparison with native likelihood for every guard menu through four intermediate owners](test_stationarity.py)

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.causal_stationarity.guard_reference.stationarity --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/causal_stationarity/guard_reference/test_stationarity.py
```
