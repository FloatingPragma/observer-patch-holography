# Same source inertia and work, different distant response

**At 64 pitches the response differs by 31% between two sources that agree on total work and translation inertia.** A local electrical comparison predicts which source will do more. We can now vary the source alone, in addition to the [receiver reversal](NOTE.md#which-comparison-could-isolate-an-extra-pull).

[Protocol](DESIGN.md) · [Local readings and distant slopes](matched.json) · [Calculation](matched.py) · [Checks](test_groups.py)

## Exchange the weights

Label the four source rings lower, red, green and blue. Keep the same holders, charges, field calibration, rate, schedule, stop procedure and receiver in each comparison. Set $t_i=h_i F_{1i}$, the neighbouring real correlation times the isolated hop visibility. Use only balanced first and second windings. Choose the first with probability $1/2+t_i/F_{1i}$ and the second otherwise. The visibility is read locally before this choice. All probabilities are in range. Both windings have the same chord correlation $-1/2$.

The [isolated work and kick](SCANS.md) give $W=4-\sum_i t_i$ on the four rims, $M=\sum_i 6/t_i$ and the source scan $A_s=\sum_i q_i^2t_i$. The full release work adds the same outward terms. The occupied positions, outside preparation and diagonal costs have unchanged probabilities. Exchange two of the four $t_i$ values, keeping the charges in place.

| Source | $8t$ in ring order | Rim work | Translation inertia | Electrical source factor |
|---|---|---:|---:|---:|
| C | 2, 3, 3, 2 | 2.75 | 80 | 3.25 |
| D | 3, 2, 3, 2 | 2.75 | 80 | 4.25 |

The multiset of individual kick curves agrees. Even the entire total-work curve at a common centroid impulse agrees, since the shares $6/(Mt_i)$ permute with those curves. An addressed kick can tell which ring has which response. An electrical phase also distinguishes them. These are not identical local records.

Weigh each placement before averaging over permutations of the three outer entries. At zero drive the receiver sees identical source position probabilities. At first order only one source edge can enter the response. Its signed contribution is proportional to $t_i$, including the derivative of the stopping kick since the zero-drive recoil is fixed. Thus one can average the $t_i$ over those six placements in the remote calculation. One cannot average them before inverting the local recoil.

## Check the other end

The prediction for D divided by C tends to $17/13=1.307692\ldots$ at large range. The two columns headed C and D are inward acceleration derivatives per imposed source rate, in $10^{-9}$ units. The parked column is an acceleration at zero rate in $10^{-9}$ units. It is the same for C and D.

| Wait | Range | Parked | Slope C | Slope D | D / C |
|---:|---:|---:|---:|---:|---:|
| 334 | 32 | 23.35678 | 1.32930 | 1.77688 | 1.33670 |
| 334 | 64 | 0.66668 | 0.30036 | 0.39300 | 1.30842 |
| 392 | 32 | 32.17287 | 1.41713 | 1.92426 | 1.35786 |
| 392 | 64 | 0.91832 | 0.30175 | 0.39523 | 1.30978 |

The parked values come from the real chord visibilities after the rest correction. In isolation the six equal spoke contributions sum to zero. With the parked source, cross phases survive. At these two waits the parked acceleration falls by a factor of about 35 over the measured doubling. Two positions do not determine its asymptotic power. Only the **change with rate** has the [inverse-square derivation](SCANS.md#why-the-angular-sums-apply).

A second source control uses the first winding with probability $3/4$ on every ring. This halves every $t_i$ and doubles $M$ to 96.73159524. Each of the four measured slopes halves exactly. Two original copies also weigh 96.73159524, yet their leading response doubles. Thus even an inertia restricted to this one kick method cannot fix the source strength per unit rate.

## Keep the centre fixed in each trial

The first permutation test can move the centre defined by the kick weights on individual placements. Keep all three outer weights equal instead. For E choose $t=(1/4,3/8,3/8,3/8)$. For F choose $t=(11/24,11/36,11/36,11/36)$. Both have total work $21/8$ on the rims and translation inertia 72. Both centres coincide with the lower ring in every placement. Their source factors are $27/8$ and $121/24$, so the limiting F/E ratio is $121/81=1.493827\ldots$. At 64 pitches the ratios are **1.49506 and 1.49738**. At 32 they are 1.54343 and 1.57994. This test matches linear recoil and total work. A finite kick away from zero can distinguish the individual curves. [Exact equalities](Bounds.lean) · [Source counters and all six slopes in order](matched.json)

A separate [single opening](impulse/NOTE.md) avoids the repeated source phase operation. The sum across lags retains the leading response, though individual lags give both signs. None of these tests excludes a common gravitational term on a different physical comparison.

From RER run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups.matched --verify
~~~
