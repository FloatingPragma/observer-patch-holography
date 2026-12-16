# X can recover the source from the accepted copies alone

[Operational screen](README.md) · [Exact frequencies](stock.json) · [Calculation](stock.py) · [Tests](test_stock.py) · [Lean](Stock.lean)

## 1 · Which report carries the information?

The [five v5 routes](../README.md) use Level 10 of job `20261216-v5-r13952-02`. The [run manifest](../../../../cloud/receipts/level10/manifest.json) has SHA-256 `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667`. Before the booked pulse, X and Y jointly record their incoming loads at X's last primary contact. X's own load there is one. Write $L$ for the reported load on Y's side and $G$ for X's subsequent grant at B. Both are discrete events on X's local record. The calibrated booked hand and blades alone conditionally lose the source information. The **preceding load report** retains it.

The [replay](stock.py) reads X's own `rows.u8` bytes only for this inference. Bits 2 and 3 of byte `4 + slot` give the peer's incoming load. Byte 22 gives the booking status. It then checks the reciprocal report, the sharp inputs and B's independent evidence from the [excerpt](../level10.json). In the listed route order the recorded $(L,G)$ pairs are $(1,1),(1,1),(1,1),(2,1),(2,0)$. Hence the reported double at the last contact can accompany either booking outcome. One selected shot does not measure the probabilities below.

## 2a · An inverse with the refusals withheld

Use fresh copies with the same protected seat, Y–D strict opener, then Y–Z source and finally Y–X. Z's incident load distribution is $p=(p_0,p_1,p_2)$. Put $\chi=p_0+p_2$. A nonsingle propagates from Z to Y with probability one half. The second placement independently carries it to X on half the remaining copies, costing X its appointment. Thus the complete law of these two public coordinates is

| Incoming $L$ | Accepted $G=1$ | Refused $G=0$ |
|---|---:|---:|
| 0 | $p_0/4$ | $p_0/4$ |
| 1 | $1-\chi/2$ | 0 |
| 2 | $p_2/4$ | $p_2/4$ |

X retains **only** the conditional frequencies $q_i=\Pr(L=i\mid G=1)$ for $i=0,2$. X needs no trial total, elapsed time, charge, private collar or Z label. Put $q=q_0+q_2$. Since $4a q_i=p_i$ and $a=1-\chi/4$, the exact inverse and its predictions are

$$
p=\frac{(4q_0,\,1-3q,\,4q_2)}{1+q},\qquad
a=\frac1{1+q},\qquad
 W=\frac{q}{2(1+q)},\qquad
 \mathbb E j_{YZ}=\frac{3(q_0-q_2)}{1+q}.
$$

The units are the same as the [source work comparison](../README.md). B measures the held-out grant frequency and Y measures the two independent electric moments $W=\mathbb E(j_{YZ}^2/18)$ and $\mathbb E j_{YZ}$ on the source seam. The prediction uses the same fair placements and the absence of any extra load-dependent selection. If populations $q,q'$ differ by at most $\epsilon$, the predicted $a$ differs by at most $\epsilon$ and $W$ by at most $\epsilon/2$. The admissible population range is $0\le q\le1/3$. Empirical frequencies require sampling errors before exclusion.

At the native reference the two input frequencies among grants are each $1/26$. The prediction is $a=13/14$ and $W=1/28$. The two sources $14p=(3,10,1)$ and $(1,10,3)$ preserve both values, but X sees $(3,1)/52$ and $(1,3)/52$ respectively. The held-out signed current is then $+3/28$ or $-3/28$. A biased placement control with first transfer probability $1/3$ and second $3/4$ preserves the loss probability for a nonsingle. The inverse detects it by failing the held-out grant rate.

The checker computes all 175 label columns and nine mixture tests by summing the [registered comparison](../../../../dynamics.py). These are predictions on matched preparations. The reciprocal records independently check which comparison occurred on each archived route.

## 2b · Choice of regional entropy matters

The histogram of successes identifies the source law. Its entropy need not equal the entropy of the observations used to identify it. Let $H_Z=H(p)$ be the incident source entropy and $H_X=H(L,G)$ use **all** accepted and refused copies. With the five supported cells above ordered as in [the receipt](stock.json), write $r$ for their probabilities. The native reference has $r_*=(24,1,1,1,1)/28$. Since $r_1=2a-1$ for the largest cell,

$$
 H_X+2\log24\,a=\log28+\log24-D(r\Vert r_*).
$$

At the native reference, every two-sided source variation therefore gives
$$
 dH_X=4\log24\,dW,\qquad
 dH_Z=8\log5\,dW,\qquad
 dH_Z-dH_X=4\log(25/24)\,dW.
$$
[Lean](Stock.lean) verifies the inverse and the derivative with the five observed weights, and checks the residual inequality below. The source derivative is in [Boundary.lean](../Boundary.lean). If both registers were used as the same regional entropy with the **same** area term $b=\eta\,dA$, any residual bounds $|dH_X+b|\le\delta$, $|dH_Z+b|\le\epsilon$ must obey
$$
 \epsilon+\delta\ \ge\ 4\log(25/24)\,|dW| .
$$

For nonzero work variation the two exact identifications are incompatible. Each register separately has a saturated entropy bound and identifies the incident law. This distinction prevents choosing the gravitational area coefficient solely by saturating an available local entropy. A derivation of the regional observable and an independently measured fixed-volume area still have to select the physical comparison.

Run from the repository root

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.area
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/entropy/area
python -B -m "$pkg.stock"
python -B -W error -m pytest -q -p no:cacheprovider "$folder"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Stock.lean")
```
