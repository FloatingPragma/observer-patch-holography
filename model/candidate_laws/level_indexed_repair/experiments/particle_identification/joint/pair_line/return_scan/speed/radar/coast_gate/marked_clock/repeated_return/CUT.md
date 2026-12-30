# What changes if the target has to survive halfway through?

**A target that survives 32 cycles must exceed 115.882 projectile masses if all three paid bearings describe backward motion.** The [energy count alone](README.md) gives 96 under those assumptions. The improvement comes from requiring the target to be on its mass shell at an intermediate cut. No speed value, individual outgoing energy, collinearity of the products or reset of the target is needed.

This tests a proposed interpretation of [level-indexed repair v0.1](../../../../../../../../../../RULE.md). The final law remains open. On the [long exposure](lepton_comparison/README.md), J pays X three times per cycle. X pays J, D and R once each. The [bearing surveys](bearings/README.md) give negative forward projections on all three outward contacts. Whether physical momenta have those signs, whether the guide exchanges momentum, and whether the same massive species enter and leave are open.

## 2a and 2b · A test at any completed cycle

Adopt the [massive-beam premises](README.md) in one lab frame. One target of fixed mass $M$ starts at rest. The projectiles all have mass $m>0$ and arrive at one common velocity. Only the target and these projectiles exchange four-momentum. Require the target alone to remain between cycles, with the outgoing products from completed cycles gone. Use projectile mass units and set $c=1$, write $x=M/m$ and denote an incoming four-momentum by $(\gamma,s,0,0)$ where $s>0$ and $\gamma^2-s^2=1$.

Choose a cut after $k$ of $N$ cycles. Put $a=3k$. Require only that the **sum** of the first $a$ outgoing longitudinal momenta is nonpositive. In the remaining cycles let at least $b>0$ outgoing products have strictly negative longitudinal momentum. Then

$$
\boxed{x^2-(a+b)x-ab\gamma>0.}
$$

To see this, write the target momentum at the cut as $(E,p,\mathbf t)$. The sign assumption gives $p\ge as$. The first $a$ outgoing products together have invariant mass at least $a$, since in their common centre of momentum each contributes at least one unit of energy. Their excess squared mass is

$$
D=(x+a\gamma-E)^2-(as-p)^2-|\mathbf t|^2-a^2
  = 2[as p-(x+a\gamma)(E-x)]\ge0.
$$

The equality uses $E^2-p^2-|\mathbf t|^2=x^2$. In the incoming beam frame, each later backward product costs strictly more than $\gamma$, every other outgoing product costs at least one and all arrivals supply just one each. The target finishes with at least $x$. Its energy at the cut therefore satisfies $H=\gamma E-sp-x-b(\gamma-1)>0$. Now expand

$$
(\gamma-1)[x^2-(a+b)x-ab\gamma]
=(x+a\gamma)H+\tfrac12\gamma D+xs(p-as).
$$

Every term on the right is nonnegative and the first is positive. This proves the bound, allowing arbitrary transverse recoil.

## Apply it to the recorded counts

If all three signs transfer in every cycle, take $b=3(N-k)$. At fixed $N$ the product $ab$ is largest at the middle cut. Since $\gamma>1$, even without a speed calibration the ratio must exceed the positive root at $\gamma=1$. For even $N$ that root is $3N(1+\sqrt2)/2$.

| Completed cycles | Energy count, all three backward | Middle cut, rounded down |
| ---: | ---: | ---: |
| 32 | 96 | 115.882 |
| 207 | 621 | 749.610 |
| 4,096 | 12,288 | 14,832.928 |

One can limit the extra bearing premise to the first 32 cycles. If the first 96 products together have nonpositive forward momentum and only the return to J is known to go backward thereafter, use $a=96$ and $b=4064$. The lower bound becomes **4,251.760** instead of the one-return count of 4,096.

Using the [same comparison ratios and uncertainty margins](lepton_comparison/README.md), with all three signs transferred, **58 cycles** suffice to exclude an electron beam on a muon target, and **961** suffice for an electron beam on a tau target. Those are prefixes of the recorded 4,096 cycles. They are sufficient lengths for this inequality over ten stated standard uncertainties. No measured lepton mass enters the bound.

## How the inference can fail

One backward product per cycle does not imply the first block's net sign. For example take $x=9/2$, $\gamma=5/4$, $s=3/4$. Let two arrivals per cycle pass forward unchanged. Reverse the third elastically in its centre of momentum with the target, carrying the target recoil into the second cycle. The two reflected lab momenta are $-231/520$ and $-77919/8408920$. Yet the first three outputs together go forward. Substituting $a=3,b=1$ would give a negative margin of $-3/2$. This example satisfies the one-return energy bound.

Run `python -IBS cut.py` here to check the original paid books and bearing surveys, both exact recoil examples and the rational brackets. The isolated massive-beam account can fail while the original work readings remain valid. The result gives no absolute mass or species assignment at X.
