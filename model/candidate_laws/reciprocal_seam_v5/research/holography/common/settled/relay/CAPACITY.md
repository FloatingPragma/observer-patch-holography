# Short proof from a saturated exterior capacity to Einstein

**The v5 records prove the first equality below. The physical capacity premise remains open.** This proof uses the quantitative OPH Einstein theorem. It does not require a direct measurement of gravitational acceleration.

**[A concrete tangent bound](../sky/TANGENT.md).** On the same registered fork a different fixed reader has a quadratic slack for the angular Fisher area after subtraction of a measured blank offset. [That experiment](../sky/README.md) establishes a first variation for the specified records. It does not establish the absolute budget or proper-area hypotheses below for the D register.

## 2a · The measurement already in hand

Use [fork 204](../journey/README.md#which-readings-belong-to-the-archive), v5 Level 202 shot 0. Let $p$ be the probability that the neutral signal is on BD. D distinguishes outside, B, D. On matched trials C records an AC flip with frequency $F=(1-p)/2$. The exterior has two possible completions outside and one for each inside answer. At the fair reference $p=1/2$,
$$
 S'_D=-C'=(\ln2)p',\qquad C=2(\ln2)F .
$$
Here $C$ is expected exterior log multiplicity in nats. [The primary proof](Fork.lean) and the [OPH register](../firstlaw/README.md) establish the cancellation. [Monitored releases](../journey/README.md) preserve it with the stated selection. The [unmarked control](../journey/QUANTUM.md) excludes using exchange action alone for that other register.

## 2b · The physical step

On a two-sided family of the **same proper-volume ball**, let $A(t)$ be the independently reconstructed rim area and $\eta=1/(4G_N)$ in natural units. Let $b$ be the independently fixed budget for all unchanged records. It suffices to prove
$$
 C(t)+b\le\eta A(t)\quad\text{near zero},\qquad C(0)+b=\eta A(0).
$$
The differentiable unused capacity has a minimum at zero. Hence $\eta A'=C'=-S'_D$. For $p'=1$ this gives $A'|_V=-4G_N\ln2$. The **minimal first-order condition** is vanishing derivative of the unused capacity. Saturation is one sufficient way to prove it. A bound with spare capacity alone permits constant area. Neither choosing $b$ to force equality nor defining area by counting bits tests the premise.

If $A$ is the mean of two fixed, volume-matched arm areas, let $e$ bound the mean unused capacity at the fair reference, with each unused budget nonnegative. For unit transfer, $|\ln2+\eta A'|\le 2e$ by subtracting the two unused budgets. Thus $e<(\ln2)/2$ is already sufficient to prove contraction. [The existing geometry comparison](../returns/AREA.md) exhibits identical measured axial ranges and fixed volumes with different area responses. The current measurements leave this test undecided.

## Einstein implication

For a common calibrated geometry and source in [OPH's ten timelike directions](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175), write $k=4\pi\ell^4/15$. The needed small-ball identifications in each frame are
$$
 S'_D=2\pi k T_{nn},\qquad A'|_V=-k(G_{nn}-\Lambda).
$$
These are separate physical premises. Substitution gives $G_{nn}-\Lambda=8\pi G_N T_{nn}$. The ten contractions determine the symmetric tensor, so $G_{\mu\nu}+\Lambda g_{\mu\nu}=8\pi G_N T_{\mu\nu}$. One comparison supplies at most one contraction. For finite errors use the [explicit residual bound](README.md#three-comparisons-for-the-einstein-implication) with stationarity error $2e$ for the affine unit transfer. The continuum limit requires errors $o(\ell^4)$ on the same family. This establishes no value or sign of $\Lambda$.

[Capacity.lean](Capacity.lean) invokes [OPH stationarity](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L38) and the ten-frame theorem. [Replay](capacity.py) checks their proof bodies with the local declarations. Run from the RER root.

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.relay.capacity
```
