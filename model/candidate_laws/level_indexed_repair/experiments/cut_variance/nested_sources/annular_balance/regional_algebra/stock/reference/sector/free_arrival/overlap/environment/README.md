# One independent payment separates the two regions

**2a and 2b · OW-19, OW-26 and OW-27.** Adding an independently chosen exterior payment really does give the next group of observers new information about the same trial. On each of four bounded Level 202 openings we found a change of preparation weights for which the middle group's entropy falls and neither neighbour's falls. These are changes, with no assertion that the larger group's total entropy is lower.

The [weak spherical comparison](../../../../../../../shell_survey/WINDOWS.md) then predicts a **negative change in the inner band and a positive change in the outer** if these entropy changes alone measure the corrected area response. This is incompatible with one common change in exterior strength. The signs concern a combination of lensing and motion. No gravitational acceleration was supplied or measured in these trials.

## What was recorded

On each [original preparation](../README.md), admit one unit at a working home just outside contact depth 8. Use all 40 distinct such homes equally and independently of the grant choices. The laboratory supplies this randomization by weighting the complete census. No further grant enters the journey. The 80, 110 and 145 observers at depths up to 6, 7 and 8 pool their original histories and subsequent paid entries, ordered on each observer's book. The before and after cuts, clearance and access to the groups' completed lists, including blanks, are supplied. Contact depth counts steps from 0. It supplies no physical length.

All 2,560 native continuations, containing 1,254,544 transfers including absorption, agree word for word with [single-unit replay](read.py) from the earlier issues. Across all four panels each larger group distinguishes strictly more outside choices on every preparation. Discarding the payloads preserves the class counts and multiplicities used below. At one fixed known outside home every group instead has just one new history conditional on the preparation.

**Entropy calculation.** Each group [already identifies](../EXTERIOR.md) the original setting $j$ at its opening. Group the 40 exterior choices by the new interior books they produce on that setting. For class sizes $n$ set $D_{Rj}=\prod n^n$. The new information conditional on $j$ is $\ln40-\ln D_{Rj}/40$. Reweight the sixteen original settings by $(1+t v_j)/16$ about $t=0$, keeping the exterior choice independent. The original entropy is stationary. The complete slope $s_R$ satisfies
$$
  \exp(640s_R)=\prod_j D_{Rj}^{-v_j}.
$$
Every sign below is a rational comparison to one.

## Reading the signs

Number settings by the four bits donor 3, grant 9, grant 4 and grant 6 from low to high. Write $W_m(j)=(-1)^{\mathrm{popcount}(m\ \&\ j)}$. The [registered test](PLAN.md) used masks 7, 11, 13 and 15. The following discriminating directions were selected **after** the census. Each keeps every individual grant frequency and the full distribution of total funding fixed. On the three Walsh rows all two-choice distributions and the entire joint distribution of optional grants also stay fixed.

| Opening | Direction $v$ | $s_6$ | $s_7$ | $s_8$ |
|---|---|---:|---:|---:|
| 1520 | $2W_7+W_{13}$ | 0.000773 | −0.002140 | 0.021525 |
| 1522 | $W_{15}-W_{11}$ | 0 | −0.001419 | 0 |
| 1524 | Additional comparison below | 0.003054 | −0.000731 | 0.000395 |
| 1525 | $4W_7-3W_{11}$ | 0.001743 | −0.002873 | 0.016008 |

Use $v=(6,-6,-4,5,-2,1,0,0,0,0,-1,0,1,0,0,0)$ on 1524. It changes some pairs and gives the exact ratios $282429536481/40000000000,\ 285311670611/455625000000,\ 84375/65536$. On 1522 only the middle ratio differs from one, at $156250000/387420489$. All four comparisons admit either sign of $t$ for $|t|<1/7$.

Let independent observers establish ordered areal radii $0<a<b<c$ for these cuts, in a weak static spherical reconstruction. Let $U$ average the signed change in $r^2(2g_{\rm lens}-g_{\rm motion})$ uniformly in squared radius. Assume $s_R=\eta_R B_R$ with positive conversion at each radius and $B_R=-\delta A_R+2\delta V_R/R$. Then
$$
 U_{ab}=\frac{c_{\rm light}^2}{4\pi}\frac{b s_7/\eta_b-a s_6/\eta_a}{b^2-a^2}<0,\qquad
 U_{bc}=\frac{c_{\rm light}^2}{4\pi}\frac{c s_8/\eta_c-b s_7/\eta_b}{c^2-b^2}>0.
$$
[Lean sign proof](Opposite.lean). The signs remain opposite for every positive conversion. A jointly inferred inverse-square change throughout the exterior would give equal means, including when it is zero. An extended response or a different entropy observable could give different means. The added unit could itself source a response. No test here shows its gravitational passivity, a spherical interpretation of the cuts, equilibrium at fixed volume or which observational degrees of freedom carry physical entropy.

## Why opening 1524 needed a second test

Equality requires $s_7=A s_6+B s_8$, with
$$
 A=\frac{\eta_b}{\eta_a}\frac{a(c^2-b^2)}{b(c^2-a^2)},\qquad
 B=\frac{\eta_b}{\eta_c}\frac{c(b^2-a^2)}{b(c^2-a^2)}.
$$
For fixed radii and conversions the four registered response columns must lie in this plane. The first three columns have determinant between $-1993$ and $-1992$ times $10^{-9}$ on 1520, between $219$ and $220$ times $10^{-9}$ on 1522. On 1525 rank two gives a normal of signs $(+,-,-)$, incompatible with $A,B>0$. The replay bounds each logarithm with a rational series and tests all vertices of the resulting boxes.

**1524 passes this test with radius-dependent conversions.** The first two columns coincide and the last two coincide. They require $A=1$ and $0.17215<B<0.17216$. A common conversion would require $A<1$. The fitted relation survives shifting donor probability separately at each fixed optional mask. Those eight directions reduce to two generators and zero, so their success is algebraically dependent. The broader comparison in the table breaks the relation. This preserves the narrower success without treating it as a prediction on fresh openings.

To distinguish the accounts experimentally, first test whether independent volume and area surveys give these opposite changes on 1522, with the same exterior background. If they do, compare motion and light in those bands. If they do not, the completed-book entropy alone fails that physical identification. Neither outcome here settles free fall, the unfitted coupling, gravitational delay or a galaxy profile.

## Replay

Run `python3 -IBS read.py`. In the model environment `python3 -IB native.py` checks the original 80 controls on 1524. `python3 -IB all_native.py` checks all 2,560 trials from fresh openings, reserving once per opening and copying each prepared bank before each independent release. The two sets use opposite service orders on the shared 80 trials. From RER’s `Lean/`, use `lean -DwarningAsError=true ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/environment/Opposite.lean`.
