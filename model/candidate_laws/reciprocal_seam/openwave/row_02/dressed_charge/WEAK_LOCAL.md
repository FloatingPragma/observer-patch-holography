# Can A locate the stopped charge without losing R's spin comparison?

**Yes. One bit locating the charge at A preserves the entire input on either answer.** A can hold both directions in two of its own slots with identical exterior readings. A second experiment on independent copies finds entanglement between those slots and R. It rejects a hidden spin carrying the reference alone, even when both observers' separate tables match exactly.

[Simulation](weak_local.py) · [Independent checks](test_weak_local.py) · [Stopped inputs](WEAK_REST.md) · [Single moving negative](WEAK_TRANSIT.md#which-charge-sees-the-force)

## Ask only whether A holds the negative

Use fresh Reciprocal Seam replicas of booking 79044661257994 on `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 holds an isolated reference. After 34 neutral exchange exposures on all 74 contacts with electric prices active, park the release and prices. Keep the four-position flag of the [two-link experiment](WEAK_TRANSIT.md#which-charge-sees-the-force), with success probability .000391564. R has U at 7 and L at 6. The leaf 1553752968 has D at 1. The remaining L can occupy Z 1553752996 port 1, A 1553752664 port 2 or 0, or H 1553752688 port 3 in that order. Other moving slots are empty.

Apply either [calibrated stop](WEAK_REST.md#the-stopping-rule) from the [deposited counts](weak_rest.json). A counts the combined charge of ports 2 and 0 in a single neutral pointer. Charge $-3$ thirds gives the projector $F_A=\operatorname{diag}(0,1,1,0)$. Zero gives $I-F_A$. The two A positions produce identical electric writes. The outside result leaves the Z and H alternatives coherent. No separate owner or port sign survives. Reading both exterior cuts separately would spoil this property.

## Why the answer preserves the input

Write $P=YY^\dagger$ for the **fitted stopped** projector with $Y$ any orthonormal pair of columns. Call the rows $r,u,v,z$ and stack $r,v$ into $L$ and $u,z$ into $B$. The stop gives $L^\dagger B=\kappa I$ with $\kappa>0$ and $\operatorname{tr}(L^\dagger L)=1$. Thus $D=L^\dagger L$ satisfies $D(I-D)=\kappa^2 I$. Its eigenvalues sum to one, so $|\det L|=\kappa$. Consequently $B=\kappa(L^\dagger)^{-1}$ is the adjugate of $L^\dagger$ times a phase. This makes $u,v$ orthogonal with equal lengths, and likewise $r,z$.

For either answer $F$, put $p=\operatorname{tr}(PF)/2$. Then $Y^\dagger F Y=pI$. Each answer occurs with the same probability for every input, and $FY/\sqrt p$ preserves its inner products. For these stops both probabilities lie strictly between zero and one. The two isometries for the two answers placed side by side give a basis in which $P$ has diagonal blocks $pI,(1-p)I$ and off-diagonal blocks $\sqrt{p(1-p)}I$. Hence
$$
 W_F=(P+F-I)/\sqrt p,\qquad W_F^\dagger W_F=I,\qquad W_F F P=\sqrt p P .
$$
Use the recorded answer to apply $W_F$ by [slot phases and routed exchanges](WEAK_REST.md#which-readings-set-the-preparation), including every signed write and returning A port 10 to vacancy. This supplied controller can do work. It restores the input jointly with any reference. The recorded answer may be kept.

The [calibration bound](WEAK_REST.md#resolution-and-replay) places every true stopped direction within projection error $\delta<2.22\times10^{-6}$ of the fitted plane. This bound also applies with a reference. A normalized projection changes any probability by at most $\delta$. For the return, set $V=\sum_F |F\rangle\otimes W_F F$ and $\eta=\sum_F\sqrt{p_F}|F\rangle$. Then $(\langle\eta|\otimes I)V=P$. The overlap of the actual and ideal outputs is at least $1-\delta^2$ on any purified input. Their trace distance is at most $\sqrt2\delta$, also after copying or forgetting the answer.

## Which two degrees carry the correlation?

Prepare two independent releases and require both four-position flags, then two A answers. A compares only its two orbital slots in each replica. R compares its two references. Each reads the commuting signs $Z\otimes Z$ and $X\otimes X$ locally, using a fresh coherent pointer for each product. Control both factors from the same pointer in an equal superposition, then read the pointer in the interference basis. At A, $Z$ gives a minus phase on port 0 and $X$ interchanges ports 2 and 0 through vacant port 10. The latter uses swaps along the path and reverses the routing. Neither operation interrogates an extra internal label.

The four sign pairs $++,+-,-+,--$ resolve the Bell basis. Only $--$ is odd under exchange of the two orbital registers, and likewise for the references. This is a comparison of replicas. Its sign carries no assumption about particle statistics. The experiment supplies the two-copy pointers and assumes identical independent preparations, aligned charts and coherent storage. Bell readings consume these copies. The reversible location measurement needs no second copy.

Write $\sigma$ for the joint table on the A orbital and R after the two localizations, expressed **per copy**, with any other degrees traced out. Let $d$ be the frequency of R odd and $m$ the frequency of disagreeing exchange signs. The swap identity $\operatorname{tr}[S(a\otimes b)]=\operatorname{tr}(ab)$ gives
$$
 \operatorname{tr}\sigma_R^2=1-2d,\qquad \operatorname{tr}\sigma^2=1-2m .
$$
Every separable table has $m\ge d$. Expand it into pure product terms and bound each squared orbital overlap by one. Thus $m<d$ witnesses orbital entanglement with R without assuming purity. In addition the largest eigenvalue of $\sigma$ is at least its purity. Projecting a purification onto that eigenvector and normalizing shows that **any** extension is within trace distance $\sqrt{2m}$ of a product between the joint A and R pair and the remaining degrees.

## Independent readings

Predict $d$ from the three reference sign means $v$ in each deposited current bank by $(1-\|v\|^2)/4$. The fitted isometry preserves the reference. For signed mean radius $e$ from the [first release](WEAK_TRANSIT.md#replay-and-errors) put $b=\sqrt3 e$. Include uncertainty
$$
 (2\|v\|b+b^2)/4+2\delta(1+1/\sqrt{p_A-\delta}).
$$
Indeed the unnormalized A branch differs from a vector in its fitted image by at most $\delta$. Dividing by the true branch norm bounds the sine of the angle to the corresponding fitted vector by $\delta/\sqrt{p_A-\delta}$. Compare also the input to its fitted projection, and add the two copies' errors.

| Stop | Predicted A | Measured A | Predicted R odd | R odd given both A | Pairs at A |
|---|---:|---:|---:|---:|---:|
| $\pi/6$ | .46182966–.46183409 | .46182949–.46183570 | .17289778–.17291977 | .17290304–.17291648 | 150,811,372,468 |
| $\pi/4$ | .42495167–.42495610 | .42495080–.42495702 | .17289751–.17292005 | .17290175–.17291636 | 127,687,807,787 |

Neither bank recorded a mismatch. Both give $m<1.07\times10^{-10}$, bounding the extension distance by .0000147. Skipping the stop gives $d$ in .15671906–.15673419 on the same A selection. Mere location can change the reference spectrum.

* Pin the orbital at port 2 and let a hidden qubit purify R, keeping the flag probabilities. Then $m=d$, measured .17290–.17292.
* Give the orbital its full measured marginal independently of R and its hidden qubit. Both separate tables agree with the coherent model, including each site's two-copy comparisons. This gives $m=2d(1-d)$, measured .286015–.286032.
* Copy the slot and forget the copy. R odd conditioned on equal slots stays below $2.05\times10^{-10}$, just as on the coherent runs. Yet $m$ exceeds .239. The equal-slot check alone would miss this loss.

The first two controls supply a hidden degree solely to test an alternative interpretation. The third is a change of apparatus on the same release. A separate [detector check](test_weak_local.py) doubles every local exchange rate during A's comparison with the same timing and routing. Each intended swap then gives identity, forcing the second sign positive and $m=d$ even for the coherent input. The orbital inference requires calibrated exchanges.

On separate pairs restore the first copy on **both** answers and leave the second untouched after the same stop. Compare the total swap of the four positions and the reference. Label positions by two bits. Use the same two-copy signs on each bit and on R and multiply the three exchange signs. Position bit flips are four-position permutations with the corresponding electric translations. For pure inputs the odd rate is half the infidelity, averaged over both answers. Each stop gave zero odd readings among over 707 billion pairs passing both first flags, bounding that rate by $1.93\times10^{-11}$. This verifies the actual incoming column separately from the uniform return bound.

## Replay and scope

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_local`. Seed 79044661258171 supplies $2^{62}$ simulated pairs per bank, drawn in aggregate. The first flags and then the site counts list neither, second only, first only, both. Bell tables index A by row and R by column. Return counts give even and odd for A and outside. For $n$ retained trials use binary radius $\sqrt{\log(8192/.01)/(2n)}$ or upper limit $1-(.01/8192)^{1/n}$ for zero occurrences. The union bound covers the calibration and test means at 99% conditional on the computed probabilities and ideal controls, with fewer than 4096 comparisons. These are fresh simulations with frozen count-based settings. The counts measure simulation sampling error.

The comparison identifies where R's correlation resides on this paused preparation. A separate hidden spectator is unrestricted. A spin rotation at fixed orbital, fermionic exchange, lepton family identity and a free rest mass remain open.
