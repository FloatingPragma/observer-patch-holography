# Can a light survey measure the area of a birth patch?

One fixed exterior pulse tells observer 40 which contact closed at 59. Six exterior pulses predict how an independent local instrument responds in every direction. **The measured directional response changes even when the previous area meter reads two hexagons in both cases.** The difference matters if observers try to use the area to set Newton's constant.

[Signed records](readings.json) · [Exterior prediction](ring.py) · [Local pulses](probe.py) · [Survey](survey.py) · [Finite theorems](OpticalArea.lean) · [Independent checks](test_survey.py)

## What the stations see

Use the [strict-birth experiment](../consensus_code/). At 59 give contacts 57, 58, 56 priority in that order. The marked corner lies opposite 57. On a second sphere use 22 and contacts 9, 23, 28. In each case close one contact, retaining the other two. Accept on the first enrolled birth as before. A change of the initial stocks can change these conditional frequencies. No stock changes a closed contact. Release 20261203-electric-seams-v1 supplies the surrounding enrollment. The receipt records both [archive](../../../../RUNS.md) manifest hashes, local journal hashes and the Collider code hashes.

On fresh copies after the birth hold the material fixed. For the exterior experiment leave **all launches and receivers unchanged across the three closures**. Add a prepared set of signed electric loops and read each receiving seam outward after one comparison on its own clock. Subtract the matched blank and the initial added field. The field step and record calendar are the [c2, c3 and c6 declarations](../../../../SPEC.md). There are 14, 98 and 98 charged backgrounds per star, two distinct flux exits for every accepted pair of sharp stocks. Both signs pass on all 420 backgrounds.

| Star | Closed contact | Single exterior counter | Marked wave weight | Inferred local optical area |
|---|---:|---:|---:|---:|
| 59 | 57 | −207189542 | 1 | 4.743416 |
| 59 | 58 | −129411765 | 2 | 7.276069 |
| 59 | 56 | −168300654 | 2 | 7.276069 |
| 22 | 9 | −511111111 | 1 | 4.945050 |
| 22 | 23 | −88888889 | 2 | 6.761714 |
| 22 | 28 | −322222222 | 2 | 6.629446 |

The counter is at 40→43 for 59 and 28→31 for 22. Launch the $x-y$ profile below, scaled by 1 and 6 respectively. There are $10^8$ divisions per charge-third. A uniform loop profile gives the same counter on all three arms of each star. Reversing the launch reverses the sign to within one division. The table's area uses a stated two-dimensional survey in squared light ticks. No gravitational strength or source work enters it.

## Predict the local reading from outside

Unfold the three central corners and their nine outer neighbours into a triangular grid using the cyclic port order. Give the central triangle pins $(0,0),(1,0),(0,1)$ in unit axes at 60°. Keep the outer pins. For coincident outer sites take their average, giving nine outer transmitters at 59 and six at 22. The chart is a comparison prescription. It supplies no length calibration. Solve the zero-drift condition in the interior, making each site the mean of its neighbours counted with seam multiplicity.

Let $C$ be signed seam-by-face incidence. A loop profile $F$ adds $CF$, preserving charge. Each observed change after subtraction is the difference across that seam of

$$
 U_i(F)=\frac{h^2}{m_i}\sum_{j\sim i}(F_j-F_i)
$$

where $m_i$ is the c2 wave weight. Each path in the receipt takes three such differences in succession. Its last site lies outside the launch and its one-step response. The sum thus gives $U_i$ without reading a field inside the simulator. The integer orders clear denominators. At $h=1/3$, $m_i=d_i/6$ for $d_i\le3N$ corners on a sphere of $N$ owners. Before dividing by the launch scale the summed signal has denominator at most $9N$. Even at $N=320$, two candidates differ by more than 12 divisions. The independent exact check bounds each counter error below 0.6 division. The three-counter error stays below two divisions.

On the outside ring transmit $1,x,x-y,x^2,y^2,(x+y)^2$, zero elsewhere. Read the three paths, one per original corner. The uniform signal is $4/9$ on each path. Each unjoined corner has four exterior contacts, and a joined pair has eight. The gain per four contacts is therefore $\rho=U(1)/4=1/9$. The c2 rational decoder assumes the registered step. This gain is a consistency check within that family.

Two first-moment vectors agree and the third differs. Identify the single and double from these comparisons alone. Denote their recovered $(U(x),U(y))$ by $r,s$. Each has two contacts to the other. Harmonicity gives the positions

$$
 z_S=(5r+2s)/(28\rho),\qquad z_D=(r+6s)/(28\rho).
$$

Let $Q_i$ be the matrix of the three exterior quadratic responses, with cross term $[U((x+y)^2)-U(x^2)-U(y^2)]/2$. For $i=S,D$, $j$ the other cell and $b_S=2,b_D=1$, predict

$$
 2\Gamma_i = Q_i+\rho\left(b_i z_jz_j^T-(4+b_i)z_i z_i^T\right).
$$

A second instrument puts profiles on the **immediate neighbours** in coordinates relative to $z_i$. Its linear responses vanish. For every direction $v$, the local response to $(v^T z)^2$ is exactly $2v^T\Gamma_i v$. This follows by expanding the square and using zero drift. The exterior prediction reproduces every local matrix entry and the withheld direction $v=(2,-3)$. The [Lean proofs](OpticalArea.lean) give the path identity, exterior transfer and polarization. The [tests](test_survey.py) make the forecasts from the deposited counters. They reject a changed withheld reading.

## From directional response to area

For the local quadratic wave test $\Gamma$ is the inverse optical metric in the chosen coordinates. Treating it as a propagation metric over a finite tile is an additional interpretation. For offsets $z_j$ to consecutive neighbours put $M=\sum z_j z_j^T$ and $W=\sum\det(z_j,z_{j+1})$, with repeated spokes as needed. Give the cell a third of the area of each incident triangle. Then

$$
 \Gamma=M/(18m),\qquad
 A_{\rm opt}=\frac{W}{6\sqrt{\det\Gamma}}
            =\frac{3m W}{\sqrt{\det M}}\le6m.
$$

The bound holds for any nondegenerate two-coordinate chart with this area convention. Orthogonalize one coordinate against the other in the list of offsets. The cyclic permutation preserves both norms and Cauchy–Schwarz bounds $W^2$ by $4\det M$. A linear change of chart cancels from the area. A different choice of outer pins or regional allocation can matter.

With all three central contacts at 59 the three regular cells each give $3\sqrt3$, recovering the independent long-wave normalization. Closing one contact gives $3\sqrt{10}/2$ and $30/\sqrt{17}$. Their sum stays fixed across rotations. The **marked** difference is 2.532652. In contrast the area densities per unit chart area are $9\sqrt{10}/5$ and $18/\sqrt{17}$. The smaller footprint has the larger density.

The [capacity test](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3584) would require one positive area price on every fixed-volume transfer. Using just the closed address gives an entropy slope $\ln7$ for transfer to the small mask and zero between the two large masks. The [finer journals](../../../experiments/enclosing_survey/SLOPES.md) have other slopes. Assigning the entire marked difference at 59 to a fixed-volume area would give a conditional $G=2.532652/(4\ln7)\simeq0.32538$ in geometric tick units. At 22 the balanced difference is 1.750530 and the two large masks differ by 0.132268. Thus no positive price balances all transfers on this instrument at common fixed volume. Separately, a proportional conversion of a unit wave weight to $4\ln7$ Planck areas at one Planck time per tick exceeds the bound of six.

## A directional test of a proposed exterior

At 59 take the first orthogonal axis along the side closed by 57 and average the other two closures equally. If the first closure has probability $p$, the marked mean response is

$$
 \overline\Gamma=\operatorname{diag}(53-13p,63-15p)/288 .
$$

The two fractional slopes at $p=1/15$ have ratio $403/391$. A direct identification with the radial and transverse inverse optical coefficients of a Schwarzschild exterior at fixed areal radius would require a ratio of two. Those coefficients scale as $f^2$ and $f$ for $f=1-2GM/r$. Swapping axes would require one half. Neither holds. This tests that assignment of the local mean only. The star has no independently measured areal radius. An exterior propagation law after coarse graining could differ.

The experiment supplies a directional comparison of named observers and an optical calibration on two local patches. The common proper volume, conserved active stress, lapse and motion of a free body at surveyed radii in the [gravity chain](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L227) remain to be identified. No observed orbit or light deflection sets a parameter.

## Reproduce

From the RER root with the sibling Collider available, add `--archive` and the mounted observations directory to check the release manifests. The tests also run on the stored receipts alone.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.optical_horizon
dir=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/optical_horizon
python -B -m "$pkg.survey"
python -B -m pytest -p no:cacheprovider -W error -q "$dir"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$dir/OpticalArea.lean")
~~~
