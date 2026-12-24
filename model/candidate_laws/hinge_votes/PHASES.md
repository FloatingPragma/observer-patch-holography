# Can two local readings place the same event?

[Hinge Votes](README.md) · [Plan](PLAN.md) · [Inputs](prepare.py) · [Readers](reader.py) · [Experiment](trial.py) · [Reports](phases.json)

**2a · Yes, for delivery positions in a prepared disk.** Home 192 receives a group of nine words. One reader keeps three sums across corners. Another keeps only differences across corners. Give each its first two groups for calibration. They each recover the positions of all fourteen later groups, shuffled separately. Replacing just the sum by the previous sum makes the two readers disagree by one. Replacing just the differences reverses that discrepancy. Both readers share the same contacts. Whether they agree with an independent physical clock remains open.

| Level | Pilot seed | Turn | Centre | Other homes | Radius | Marked colours tried separately | Later comparisons |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 2 | 14130339 | 0 | 15 | 13, 14, 12 | 5 | 3 | 27 |
| 3 | 14130340 | 1 | 63 | 61, 62, 60 | 10 | 1 | 29 |
| 4 | 14130341 | 2 | 192 | 96, 195, 16 | 16 | 1 | 53 |

Use root zero. The pilot supplies signs from the first receipts. Orient a regular disk by the [periodic pattern](../hinge_ratio/patch.py). The pattern is supplied. Colour the corners so each triangle has all three colours. Choose one colour to fail its initial votes. Add one exterior failure if required for even parity. Invert tree settlement to get the opening. Repair this opening and evolve the entire sphere. Erasing all failures at the same settled signs gives a control. Its centre sums are exactly $6/7$ of the marked sums and its difference channel vanishes. No altered reading goes into the law.

## 1 · Why the two phases coexist

Write $b_{hj}$ for the incoming sign from neighbour $j$ at home $h$ and $a_h=\sum_j b_{hj}$. On the periodic extension, $a_h=\pm1$ and $a_j=-a_h$ for neighbours. To check this, the [eight by eight check](../hinge_ratio/patch.py) applies the three signed shifts to the pattern on one orientation and the transposed shifts to the other. Each gives the opposite orientation pattern before the routing sign. Multiplying by the two home signs gives row sums of opposite sign.

Write $P_{hj}$ for the map of the three slots across a contact. Define

$$
(Lu)_h=\sum_j b_{hj}P_{hj}u_j,\qquad
(Ku)_i=u_{i-1}-u_{i+1},\qquad G=L+K .
$$

At each home split $q$ into its mean vector and its difference from that mean. Use $u$ for either component. Assign $k=1$ to the first and $k=2$ to the second. The three-colouring transports both components exactly, including the third corner opposite the side. Thus $Lu=a u$ and $L^2u=-u$. Slot reversal gives $LK=-KL$. Also $K^2u$ is zero on the mean and $-3u$ on the difference. Hence $G^2u=-k^2u$.

First freeze the reflection at $s=1$. Let $E$ replicate each corner into five lanes and $W$ route them. Then $W^2=-I$ and $E^TWE=G$. With $m_t=E^Tx_t/5$, the return $x_{t+1}=W(2Em_t-x_t)$ gives

$$
m_{t+2}=m_t+\frac25Gm_{t+1},\qquad m_0=u,\qquad m_1=Gu/5.
$$

Put $\theta_k=\arcsin(k/5)$, $c=\cos\theta_k$, $C_t=\cos(t\theta_k)$ and $S_t=\sin(t\theta_k)$. The even means are $C_tu$ and the odd means $S_tGu/k$. The incoming vector from $j$ follows by substitution in the return, starting with $x_{hj,1}=b_{hj}u_h$.

$$
c x_{hj,t}=
\begin{cases}
C_{t-1}u_h-(S_t/k)b_{hj}(a_h u_h+Ku_h),&t\ \mathrm{even},\\
C_t b_{hj}u_h+(S_{t-1}/k)(a_hu_h+Ku_h),&t\ \mathrm{odd}.
\end{cases}
$$

To remove the freeze, sum the three incoming squares at a home. For each component the vectors $u_h$ and $Ku_h$ are orthogonal with constant lengths. Cross terms that contain the signs sum with $a_h\sum_j b_{hj}=1$. The sum therefore has the same value at every home. The same calculation holds for the three returning vectors $2m_{h,t}-x_{hj,t}$. The mean sector is orthogonal to the difference sector in every lane. On a common periodic tiling, routing preserves the total external square from sends to the next receipts. The two spatially constant values must therefore agree across each transfer. Internal lanes remain local. Starting from launch, every home keeps $P=P_0$ and the true reflection has $s=1$ throughout. This establishes the solution on the tiling. Local dependence transfers it to each tested home through delivery $t$ with $t+$ its contact distance from the centre at most the chart radius. No periodic identification is used in the sphere runs.

## 2a · How each reader works

Use each reader's first group to learn its own signs. For any three lane values, take the averages on the two signs separately. Their half sum and half difference give the constant and slope in a fit to $1,b$. The steady reports are exactly of this form. Write $a=\sum b$.

* For each lane sum its corner words. The first sums are $7b$. For current constant $R$ and slope $B$, form $x=R+aB/5$, $y=-aB/5$. Substituting the incoming vectors gives $x+i\sqrt{24}\,y$ equal to $7e^{it\theta_1}$ at even deliveries and $-7ia e^{it\theta_1}$ at odd ones.
* For each lane use the sum of the two differences from each corner to the others. The first columns are $bu$, where $u$ is a rotation of $(2,-1,-1)$. The majority sign in a column gives $-b$. Project each new column along $u$ and $Ku$ by dot products divided by 6 and 18. Fit the results as $r+l b$ and $w+z b$. Put $\alpha=r-aw$, $\beta=-z$, $\gamma=l+a\beta$. Then set $x=\alpha-4\beta/5+2(w+\gamma/5)$ and $y=(2\beta-\gamma)/5$. Now $x+i\sqrt{21}\,y$ equals $e^{it\theta_2}$ at even deliveries and $-i e^{it\theta_2}$ at odd ones.

Check the raw squared lengths 49 and 1 before normalization. Take the fourth power of each unit phase to cancel the parity factors. Neither reader needs a parity tag. The first two readings determine a rotation per position. The predicted rotations, recovered exactly, are

$$
\frac{433+92i\sqrt{24}}{625},\qquad
\frac{-47+136i\sqrt{21}}{625}.
$$

The ratio $\theta_2/\theta_1$ is irrational. Otherwise $e^{ip\theta_2}=e^{iq\theta_1}$ for positive integers $p,q$. Conjugate $\sqrt{21}$ alone, fixing $\sqrt6$ and $i$ in the multiquadratic field. This sends $e^{i\theta_2}$ to $-e^{-i\theta_2}$ and fixes $e^{i\theta_1}$. Hence $e^{2ip\theta_2}=(-1)^p$. But $2\cos(2\theta_2)=34/25$ would then be a rational algebraic integer. The same integer test with $46/25$ excludes finite repetition of the low rotation too.

## Finite readings and controls

For exact comparison, the steady recurrence puts each word through delivery 16 on the grid $5^{-15}\mathbb Z$. The first send is integral and each subsequent reflection costs at most one factor of five. The [enclosures](README.md) identify a unique point on this common grid. The reader gets no position from the denominator. This argument uses the proved preparation. Rounding unrelated data to this grid would be unjustified.

Give each later projection an unknown positive gain between one and two, independently per group and reader. Round each of its entries to 16 fractional bits. The half bin is $\epsilon=2^{-17}$. For a fixed sign calibration the raw phase is linear in those entries. The [tests](test_clocks.py) exhaust the vertices of each error box for all six sign patterns, with the marked corner first by cyclic symmetry. Convexity bounds the phase error by $2\epsilon$ for sums and $4\epsilon$ for differences. Since the scaled length is at least one, normalization costs at most a factor two and fourth powers a further factor four. Return **all** calibration positions within $32\epsilon$. Every list has one entry. The minimum squared separations over the tested windows exceed 0.025 for sums and 0.089 for differences. Calibration uses separate exact first reports.

The mixed controls act on records after delivery. Replacing the sum changes each corner by one third of the lane sum change. Subtracting that common change from the preceding report replaces only the differences. Both substitutions change exactly one reading. In another control, average the current and preceding unit fourth powers before comparison. The real deficit against the current appointment is $96/625$ for sums and $336/625$ for differences, checked at every step.

## 2b · What the clock comparison buys

The two calibrated positions agree at each later shared receipt. This tests the [third-event equation](../../../Lean/Time/ClockComparison.lean#L168) with a unit transfer set at the first two receipts. The common event is given by the shared packet group. The 109 comparisons include overlapping histories. They do not constitute 109 independent trials or a comparison between distant physical clocks.

Under the additional model that both exact fringes are expectations under one probability law for elapsed time, with the displayed frequencies acting by translation, the [two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63) fixes that elapsed time at each appointment if both mean deficits vanish. The [paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1676-L1689) states the premise. A normalized individual reading cannot establish those ensemble means. Other interpolations between appointments and a shared change of the apparatus rate remain possible. Finite resolution also allows late near returns. Independent clocks, propagation and a link to proper geometry remain open.
