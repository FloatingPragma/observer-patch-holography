# Observer 0 measures transmission and residence at a two-link rim

**2a · Measured response.** On the [four signed field words](../stationarity/README.md) the negative-contrast probe gives a smaller entrance flux exactly on the entropy-raising change. Calibrating on two words predicts fourteen primary load frequencies on seven mixtures, including the load at observer 0. The opposite charge gives the opposite sign. **2b · Geometry test.** A flux-weighted mean first exit supplies an independent finite analogue of the area-volume comparison. It holds the counted volume fixed. Its interpretation as a proper ball is open. A second entropy experiment on the same registration defeats this area reader at every gain.

[Proof and replay](aperture.py) · [Trial counts](aperture.json) · [Checks](test_aperture.py) · [Lean identities](Aperture.lean)

## Records and clocks

Use v5 Level 202 job `20261216-v5-r13952-02`, shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1,597,150,000 to home numbers. The [opening](../consensus/PLAN.md) fixes the primary inputs and ordered contacts. The script checks the original catalogue digest, 1,150 public histories and the 6,480 individual field decodes. Only field 340 and its recorded history are from that archived realization. Other primary alternatives are on the same prepared local opening. Every pulse and stop below is a simulated follow-up.

Use the tree omitting links 0 and 6, always zero on this opening. P includes observer 0 at 1118 and all homes within two links on this tree, namely 785, 790, 1106, 1107, 1113, 1117, 1118 and 1119. Q consists of 787, 796, 1104, 1105, 1112, 1114 and 1115. Distances here count links. A turn ends after one repetition of the prescribed contact list. Each observer reads at its **own last contact** and is idle on the remaining gates. A turn is three local visits for 1118. No proper period or simultaneous observer clock is assumed.

On fresh copies use the measured fields and a single tag at 1118 with all other labels equal. For contrasts $j=4,-4,3,-3,0$ use tag and background $(5,1),(1,5),(5,4),(4,5),(2,1)$. The [registered primary](../../../../SPEC.md#release-and-detection) preserves these preparations. The tree gives one joint tag and link word at each location. To launch at $b\in Q$ **in the same sector**, select a detection of the tag at $b$ after one of the first ten turns from 1118. Every requested preparation has numerical success probability above 0.009. A new sharp tag at $b$ with unchanged opening links could change the experiment. The sender trials in [consensus](../consensus/counts.json) calibrate which field was prepared and use their own launch conventions.

## A finite first-exit identity

Launch equally often from each of the seven outside homes. Read the tag location after a turn. If it enters P, repeat whole turns with a complete position record after each until the first exterior detection. Count consecutive interior readings, including the first. A missed entry contributes zero. These explicit monitors separate coherent turns. Crossings that reverse within one turn do not count as entries.

Write $U$ for one unmonitored turn, $M_{ab}=|U_{ab}|^2$, $K=M_{PP}$ and $T=M_{PQ}$. Use one unit of exposure per outside home. Define $A=\mathbf1^T T\mathbf1$ and $D$ as mean residence **among successful entries**. This weights entrances by actual flux. The raw entry probability is $A/7$. Unitarity gives $T\mathbf1=(I-K)\mathbf1$. Hence

$$
 A D=\sum_{n\ge0}\mathbf1^T K^nT\mathbf1
     =\mathbf1^T\mathbf1=8.
$$

There is no dark class. Each active edge offers positive transmission and positive retention. Each direct move can occur while all other relevant contacts retain. A finite path reaches the outside from every interior home. The missing sum after 256 turns is $\mathbf1^T K^{256}\mathbf1<10^{-10}$ by interval calculation. This proof uses sharp location reports. An optional coherent survival control for $j=-4$ checks contraction on those six preparations separately.

This is the finite counterpart tested against the [spacetime paper](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex), `sec:observer-instruments`, “Ball weight and volume from clocks and rays”. A convex nontrapping proper region with isotropic inward geodesic flux obeys $V=A_{\rm proper}\bar L/4$. Identifying the measured $D$ with a mean proper length and $A$ with its angular flux area would need common conversion factors, the correct incident measure, physical paths and a proper rest slice. The operational identity proves constancy of an eight-dimensional count under this monitoring.

## Which sign and which nuisance?

On a link with outward sign $s$ the probe's transfer probability is

$$
 p_k=\left(g\frac{\sin z_k}{z_k}\right)^2,\qquad
 z_k^2=g^2+[j(j+2sE_k)/216]^2,\qquad g=\pi/4.
$$

Each edge occurs once, so between any two locations a contributing one-turn path is unique. Multiplying the two-site probability gates gives exactly $M$. Interior and exterior gates can redistribute the exposure. At the rim only 13 and 14 share a parent, 1107. For that parent the two sequential transmission opportunities have combined probability $1-(1-p_{13})(1-p_{14})$. The other crossing pairs are independent. The nonzero squared singular values of the transmission block are therefore $p_7,p_{11},p_{15},1-(1-p_{13})(1-p_{14})$. Their sum is $A$. The outward signs on 7, 11, 13, 14, 15 are $+,+,-,-,-$. The direct sector exponentials check the entire one-turn probability matrix and the singular values.

On the registered cell $(J,B)=(00,01,10,11)$ use fields 347, 346, 341, 340. Only $E_{11}=-3J$ and $E_{15}=-4B$ vary. Write $A=A_0+aJ+bB$.

| Contrast | $A_0$ | $a$ | $b$ |
|---:|---:|---:|---:|
| −4 | 2.243687658 | −0.004983482 | 0 |
| +4 | 2.246542417 | +0.000715166 | −0.007578095 |
| Equal exposure of ±4 | 2.245115037 | −0.002134158 | −0.003789047 |
| −3 | 2.247586391 | −0.002410191 | −0.000536396 |
| +3 | 2.248792214 | 0 | −0.003745200 |
| 0 | 2.25 | 0 | 0 |

For −4 the detuning numerator on 15 is $16$ or $-16$, giving exact equality. On 11 it grows from 16 to 40. Transmission decreases since $\sin z/z$ decreases in this range. The measured mean exit rises from 3.56555868 to 3.57349581 turns. Equal exposure means averaging the two fluxes, then pooling successful entrants for the duration. Reversing the direction of transmission **within one sector** preserves the total by unitarity. Changing the sign of the charge contrast changes the sector.

At the [selected reference](../stationarity/README.md) the field-word entropy has slope $L\,\delta\Pr(J=1)$ with $L=\ln(4/3)$. With positive gain $\eta$, stationarity of $H+\eta\mathbb E A$ on **all** normalized transfers requires and suffices that $L+\eta a=0$ and $b=0$. Only −4 passes the direction and nuisance tests. A separate calibration must give $\eta[p_{11}(0)-p_{11}(1)]=L$. The sector was selected after comparing probes. The opposite-charge average leaves an absolute $B$ residual above 0.51 nats per unit change even if the $J$ condition is imposed. See [`StationarityReadout.ordinary_calibration` and `blind_transfer`](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean).

### Independent readback

Use the −4 entrance counts on 00 and 10 to calibrate $A_0,A_1$. A fresh anonymous mixture gives $p=(A_0-A)/(A_0-A_1)$. Predict the single-load frequencies $(1-p)/4$ at 796 before primary edge 11 and $1/4+p/12$ at observer 0 before edge 10. The seven matched mixtures from [the previous experiment](../stationarity/ceiling.json) retain their preparation weights **after** exterior selection, by repeating selection separately on the same prepared field. Pooling postselection on unknown unrelated shots could bias the mixture. The retrospective comparison uses no load counts to determine the calibration. The largest discrepancy in fourteen comparisons is 0.00001162.

Use $2^{46}$ trials per exterior launch in each of 30 sharp and seven mixture panels. Hoeffding's inequality on the entry indicator and the censored duration divided by 256, with a union bound over 469 estimates, gives simultaneous tolerance $6\,10^{-7}$ at failure probability below $10^{-17}$ conditional on the numerical sampling model. The allowance includes $10^{-9}$ probability rounding. Each aggregate flux error is below $4.2\,10^{-6}$. The largest observed count-volume error is below 0.000003. With measured calibration denominator above 0.00497, the probability error is bounded by $2(4.2\,10^{-6})/0.00497$. Including the separate original load tolerance gives 0.00043 for either prediction. The original field and load uncertainty budgets remain separate.

## What the outside homes actually see

The three guard homes of the fourteen-record proof are **inside P**. At fixed field, give Q all incident primary incoming load pairs, including parked contacts, and all its final loads. This projection separates all histories on 348 of 432 fields. On the selected cell, exterior masses in units of $1/8192$ are $(4,4,8)$ for $J=0$ and $(4,8)$ for $J=1$. One final load comparison at observer 0 resolves both mergers. Without it, merging the two alternatives removes half a bit or two thirds of a bit respectively. The derivative of the field plus exterior joint entropy is $-\ln(2)/6$ per unit change of $\Pr(J=1)$. The four-versus-three saturation uses the shared enlarged record.

**A second test with complete exterior access.** Twelve pairs with equal individual history weights, complete exterior distinction and the same boundary fields differ on exactly one internal field. For example, words 350 and 380 only change $E_9$ from 0 to 3. There are two public completions versus one, each of weight $1/1024$. Outside home 796 can use its own calibrated field count and the incoming pair at edge 6. For 350 it reads 12 or 22, for 380 only 12. The internal electric price rises by $1/2$ and the field entropy slope is $\ln 2$ toward 380. All five transmissions, their full singular spectra and their corresponding mean exits agree across this pair. The maximum error of a common area calibration based on these summaries must therefore be at least $\ln(2)/2$ nats on one outcome. Other data, including later time profiles, can distinguish the fields. This excludes these summaries on this apparatus as a universal area reader. The physical area and matched proper volume remain open.

## Replay from RER

```sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.area
f=model/candidate_laws/reciprocal_seam_v5/research/holography/common/area
python -B -W error -m "$p.aperture"
python -B -W error -m pytest -q -p no:cacheprovider "$f"
(cd Lean && lake env lean -DwarningAsError=true "../$f/Aperture.lean")
```
