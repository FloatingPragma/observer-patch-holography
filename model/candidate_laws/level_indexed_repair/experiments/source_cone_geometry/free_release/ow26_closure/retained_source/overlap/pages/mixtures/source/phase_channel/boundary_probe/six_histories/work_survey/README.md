# Can W's neighbours measure the boundary of the six-history register?

Four observers can reconstruct six distances, a tetrahedron's total face area and its volume from their paid work records. With the reporting apparatus fixed, selecting a different register date changes both area and volume. The sign reverses between the two bounded Level 202 collars.

### The observer measurements

Use W (ending in 364125) and its three doors (364100, 364126, 364114). Start at the [six-history preparation](../README.md) with W on receipt 1 and Z (364096) on receipt 9. The two ordinary reporters pay 16 grants each and Z decodes the two recorded date sums. Below, 11 and 12 denote the pairs (1,1) and (1,2). A control exchanges the right reporters' choices after the source pages are sealed. Z then decodes the opposite date in all six histories. Separately funded pilots produce the same survey records as the corresponding delivered date. Before reporting, all six give identical surveys.

On separate copies of each cut, each of the four landmarks and Z receives a dose of $N$ grants. Let $H_{ij}$ be the additional issues at $i$ per $3N$ when $j$ is funded. Both ends of every incident surveyed door record the same word. Use the bilateral work distance $d_{ij}^2=H_{ii}+H_{jj}-H_{ij}-H_{ji}$. All six squared distances, the four triangle areas and the volume follow from these counts. For example, on the narrow collar at dose 96 the six squared distances in units of $1/288$ read (189,189,189,280,278,275) for date 11 and (187,190,188,279,277,276) for date 12. The exact Gram determinants are positive, including the five-point determinant after adding the independently chosen Z. The four W landmarks form a tetrahedron. Embedding all five landmarks at their measured work distances in Euclidean space takes four dimensions. A [sixth observer](curvature/README.md) tests spherical and hyperbolic three-dimensional reconstructions against a held range. All five original landmarks also [timed native signal returns](radar/extension/README.md) on their own clocks.

| Collar | Grants per landmark | Area at 11 / 12 | Volume at 11 / 12 | Change in $A/V^{2/3}$, 11 minus 12 |
|---|---:|---:|---:|---:|
| 3 | 24 | 1.378734 / 1.358826 | .081390 / .079619 | −.000919 |
| 3 | 96 | 1.366502 / 1.363119 | .080524 / .080195 | −.001836 |
| 5 | 24 | 1.369632 / 1.381055 | .080757 / .081508 | −.015698 |
| 5 | 96 | 1.376540 / 1.388339 | .081304 / .082359 | +.000422 |

### Matching mean area and volume

After Z records its date, pay one additional grant at writer 25, either before or after the survey. Both orders spend the same amount and end with the same mechanical balances, door counts and hands. At 24 grants this intervention cannot compensate the two geometric changes. At 96 the area-volume shifts $g_{11}$ and $g_{12}$ from moving that single grant early are linearly independent. Their determinants lie in $(-3.680,-3.678)\,10^{-8}$ on collar 3 and $(6.888,6.891)\,10^{-8}$ on collar 5. The [reader](read.py) bounds the square roots by rational intervals.

Let $p=2/3+t$ be the fraction of date 11. Four histories can give date 11 and two can give date 12. The narrow ordinary window of grants 73–96 actually gives four and two date readings. We impose that reference distribution on the wide collar. The mean log multiplicity is $K=1+p$ bits and the recorded date entropy is $H=h_2(p)$. At $t=0$, $H+K=\log_2 6$, with slopes $H'=-1$ and $K'=+1$. If an experimenter also records a fair guide setting at each date, the twelve tagged histories have group sizes 4,4,2,2. Their counting ceiling is $\log_2 12$. The conditional guide entropy is stationary there, so the tagged register has the same entropy slope. Fair guide settings are a supplied mixture.

Write $m_i=(A_i,V_i)$ for a late guide at date $i$. Assign the joint early-guide weights $1/3+xt$ at 11 and $1/6+yt$ at 12. Solving $xg_{11}+yg_{12}=m_{12}-m_{11}$ gives $(x,y)=(2.04249,.92356)$ or $(7.13708,9.07553)$ on the narrow and wide collars. All four weights are positive for $|t|\leq .01$. Both mean area and mean volume are exactly constant throughout this interval. The guide frequency varies with $t$. Individual tetrahedra still distinguish the four date/guide settings. The [two-writer control](fixed_guide/README.md) tests the stronger requirement of fixed guide frequencies.

For a finite illustration, start with 600 weighted records in groups (11 early, 11 late, 12 early, 12 late) of sizes (200,200,100,100). Increase the date-11 fraction by .01 and round the target allocations to whole records.

| Collar | New counts | Change in mean area | Change in mean volume | Change in date entropy |
|---|---|---:|---:|---:|
| 3 | 212,194,106,88 | −3.85 × 10⁻⁹ | +2.09 × 10⁻⁸ | −.0103263 bits |
| 5 | 243,163,154,40 | +5.31 × 10⁻⁶ | +4.27 × 10⁻⁷ | −.0103263 bits |

These are weighted replays of the measured survey outcomes. Constant means exclude a first-order entropy compensation that uses only these two means along the specified variation, for every area gain and volume coefficient. Each specimen has its own measured tetrahedron. Identifying a proper ball at fixed volume, its full regional entropy, and the area that enters the gravity theorem remains open. In particular these data provide no inferred galaxy acceleration or lensing strength.

Run `python3 -ISB read.py` to audit the [signed survey books](books.json.gz). Run `python3 -IB acquire.py` in the simulator environment to reproduce the entire archive.
