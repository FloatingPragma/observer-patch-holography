# A field test of the 200-holder order

**The 200 holders can recover their path order from field comparisons if they know that the selected contacts form a single path. Four timed returns then reject a straight additive travel-time ruler along that order.** The light comparison uses separate stopped copies of the [wide release](../row_26/wide_push.md). It does not use the order of material service or the [colour echo](../row_26/priority_echo.md) to reconstruct the path.

[Calculation](face_order.py) · [Order and taps](face_order.json) · [Full-sphere checks](test_face_order.py)

## 2a · Separate a charge change from a change in propagation

Use the [Level 4 registration](../rest_reference/step.py), release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. These are simulated follow-ups. At raw sweep 44 hold each terminal charge placement with its full probability. Retain the electric writes and compensating exterior. As in the [stopped handoff](joined_light.md), start separate field counts with zero initial magnetic difference, one [declared field step](../../../reciprocal_seam/SPEC.md#electric-seams) per continuing write. The [v4 release](../../SPEC.md#what-stays-fixed) does not evolve spherical radiation simultaneously with mobile matter.

At handoff the outward electric mean at 2660 toward 3736 changes by +.00237718 for the plus lower and 22-cell pulse versus blank. On all six launches it increases by more than .00068 in charge thirds. Indeed the reading is +2 for a lower strictly farther along the path and −2 otherwise. This control reuses the [position laws](../row_26/wide_push.json).

On fresh copies use the [port test](port_clocks.md). For incidence matrix \(C\) let \(u_i\) be its row at port i oriented outward and \(D=\mathrm{diag}(1/(3 A_f))\) on the declared face areas. At launch add \(\pm u_i\) to face flux. At the first write the half difference of outward electric readings at j is
\[
 K_{ji}=u_j^\top D u_i.
\]
For a return use a supplied persistent mirror at j adding its signed electric reading times \(u_j\) to flux after each write. Take the mean at home weighted by launch and mirror signs, independently fair. The second-write coefficient is \(H_{ij}=g_i h_j K_{ij}^2\), allowing fixed positive sender and mirror gains. These controls can do work.

Each fixed mirror programme is linear. Differencing the launch signs removes the initial field at every write, including on every terminal placement. A change in the mixture alone therefore leaves the signed transfer fixed. Triggering a mirror on a measured background or varying its delay would require a different comparison.

## 2b · Hide the neighbour names

Give the decoder the 200 owner names and three local port indices per owner. Supply that the material guide visits each owner once along enrolled seams. Withhold the peer names, the priority calendar and all lower readings. For each port pair use the second-write returns, including local self controls. The mirrors can be active before launch. Only the sender measures elapsed time.

\[
 U_{ij}=\sqrt{H_{ij}H_{ji}/(H_{ii}H_{jj})}
       =K_{ij}^2/(K_{ii}K_{jj}).
\]

All 600 self readings are nonzero. An actual shared seam has opposite outward rows, hence \(U=1\). Parallel rows also pass. The largest value below one is \(8/11\) by exact comparison of the 600 ports. A threshold .86 works with absolute error at most .13 on U after calibration.

Connect owners if some pair passes. There are 203 possible links. Starting at endpoint 4174, exactly two simple paths visit every owner. They differ by swapping 209 and 162. **One polarity check suffices.** At 220 and 162 only the pair of local indices (2,2), counting from zero in archive order, passes. The signed first transfer there is \(+4/11\), excluding a shared seam. This check requires known outward polarity and a matched reception count. The surviving order agrees with all 199 material links. Even the full signed test leaves two extra pairs, 174–220 and 3930–3934, which cannot occur on a spanning path. Thus a parallelism test alone cannot identify an arbitrary contact.

This supplies the ordering premise of the [position comparison](../row_26/wide_push.md#2b--can-a-different-ruler-or-clock-rescue-sustained-inward-motion) under the stated path and endpoint conditions. It leaves link lengths open.

## Four disjoint apertures

Use the following fixed ports, chosen on the chart for disjoint face supports. In recovered order these are A 2660 toward 3736, B 3763 toward 3762, C 3769 toward 3774 and D 3727 toward 3725, at slots 78, 81, 84 and 87. Unit controls give

| Sender and mirror | First one-way tap | First signed home write | Home coefficient |
|---|---:|---:|---:|
| A C | −1/225 | 4 | 1/50625 |
| A D | −2/243 | 6 | 4/59049 |
| B C | −1/135 | 4 | 1/18225 |
| B D | −1/27 | 4 | 1/729 |

The first nonzero term at leg write k is \(u_j^\top D(-C^\top C D/3)^{k-1}u_i\). Lower powers vanish, by the [free recurrence](port_clocks.md). Reciprocity squares that term at write \(2k\). The test replays the actual electric and magnetic step on all six pairs of stopped means, including the mirror. A one-write buffer moves each echo one write later. Absolute error below .000009 per unit signed contrast resolves the fronts against the preceding zeros.

Suppose each sender i has an unknown positive duration \(c_i\) per write, constant launch and read delay \(b_i\), and each mirror j a fixed latency \(w_j\). For reciprocal additive travel along the path with cumulative times \(x_i\) one would have
\[
 c_i t_{ij}=b_i+w_j+2(x_j-x_i).
\]
Subtract the two returns at each sender. Both must give the same difference, yet A gives \(2c_A\) and B gives zero. With a common write duration, matching the data requires at least half a write of error on some onset. This concerns exact discrete fronts. Unresolved continuous delays within bins need independent bounds.

The full spherical channel has routes outside the selected path. The discrepancy excludes the proposed identification of these fronts with additive guide lengths, even with station delays. A folded guide, port-dependent propagation or processing, and a separate physical range remain possible. Neither calibrated proper time, bending by the moving source nor a cosmological clock follows.

Run from RER with

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.face_order"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_face_order"
~~~
