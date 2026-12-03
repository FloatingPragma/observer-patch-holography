# Separation at fixed electric charge

The registered booking from archive row 48006004 to row 48006002 carries one third of the electric unit into a neutral home. A comparison with the withheld booking gives an outward-charge difference of $-1$ at the donor and $+1$ at the receiver in thirds. With the enrolled clock, two receivers reached eight contacts from this donor have disjoint electric cost intervals. The distinction survives any exterior continuation through the unobserved ports. [Archived source and clock](source-chart.json) · [Receiver bounds](relaxed-potential.json)

## What is minimized

For each oriented seam the observers compare their signed electric readings on matched preparations. Let $f$ be the vector of their between-preparation differences in thirds, and $D$ the outward-divergence matrix. For a terminal $t$ and donor $s$, set $q_t=1$, $q_s=-1$ and all other entries to zero. The comparison asks for

$$R(s,t)=\min_{Df=q}\sum_e f_e^2.$$

This is the effective resistance of the enrolled unit-conductance graph. The electrical units of the squared reading are $(e/3)^2$. Reversing the endpoint charges leaves the minimum unchanged, and multiplying both by three multiplies the minimum by nine. The minimization ranges over all real comparison fields of the indicated divergence. Conservation of a specific harmonic circulation can further constrain an actual preparation. On an absolute background $E$, the change in $\sum E_e^2$ includes $2E^Tf$ as well as $\sum f_e^2$. No absolute-field subtraction, physical energy normalization or work reservoir enters this minimum. [Calculation](relaxed_potential.py)

A candidate node potential $p$ gives the lower bound $L=2q^Tp-\lVert D^Tp\rVert^2$ by completing the square. Route the residual $q-DD^Tp$ to the donor on a spanning tree, with signed link vector $g$. Then $D^Tp+g$ is feasible and its squared norm is $L+\lVert g\rVert^2$. The numerical voltage solve selects $p$. Rounding it to a multiple of $2^{-23}$ and evaluating both endpoints with integer arithmetic certifies the interval. Its width before outward rounding is below one millionth for every terminal tested. A second calculation eliminates each nonterminal junction by adding the rational conductance $g_{iv}g_{vj}/\sum_k g_{vk}$ between each pair of remaining neighbors. It independently verifies the bounds at the witnesses and yields exact values for the 28 actual opening bookings. [Exact and interval controls](test_relaxed_potential.py)

Shorting together every site of the geometric outer ring gives a lower bound for any additional exterior network with positive conductance. Suppressing all outside connections gives an upper bound. These Rayleigh bounds use the complete native ports in the interior at each radius. The enrolled arrival count is certified against shortcuts whenever it is no larger than the minimum duration of a path that leaves and re-enters the camera. All measurements below use that distance test. [Enrollment and journal reconstruction](source_chart.py)

## Equal arrivals and withheld rings

At radius 12 the comparison includes all 103 destinations with a shortest enrolled route starting with the registered booking. Fresh exchanges past that first gateway are commissioned continuations. The widest certified separation between costs within a single arrival count occurs at eight hops. The same higher-cost terminal also exceeds the cost at a nine-hop terminal. The exterior intervals use wired lower and open upper bounds. Enlarging the camera to radii 16 and 24 retains the radius-12 witnesses and the predicted ordering.

| Terminal row | Enrolled arrivals (hops) | Radius-12 exterior interval | Radius-24 exterior interval |
|---|---:|---:|---:|
| 48006123 | 8 | [3.492903, 4.012838] | [3.679512, 3.784086] |
| 48006722 | 8 | [2.098992, 2.325990] | [2.187728, 2.230821] |
| 48006911 | 9 | [2.186102, 2.495187] | [2.307906, 2.364052] |

On the independently enrolled one-hop bookings, all 15 fractional passages outside the Row 12 cohort enter the comparison. The lower bound at 48005948→48005947 exceeds the upper bound at 48005985→48005988 by 0.134688. At an interior series branch 48006826→48006837→48006831 two added seams cost precisely two in every exterior completion. Its terminal has degree one, and its intermediate observer has degree two with both contacts visible. The same unit slope can therefore arise from unavoidable serial electric readings. It cannot characterize all equal arrival counts. Proper distance and a colour interaction require separate physical calibrations. [All 28 opening records, selected witnesses and annuli](relaxed-potential.json)

## Transfer of the ten-face comparison

The Row 12 ten-face comparator routes material only on enrolled seams. Its controlled field spans all 41 geometric seams. Six have refusal records in the native chart. At the opening, five of the six carry nonzero contrast in the minimizing word. Rational elimination gives $37/54$ on the geometric comparator and $1749/2461$ after removing its six refused field seams. Opening the full radius-24 enrolled network gives an exterior interval of $[0.698562,0.699060]$. The historic minimum lies below this interval. At the same twelve historical terminals, ten of the geometric minima fall below their full enrolled intervals and two fall above. These source checks delimit where the ten-face results apply. [Ten-face preparation](../row_12/colour_string_tests/electric-separation.json) · [Twelve exact comparisons and refused readings](relaxed-potential.json)

The sharp arithmetic also distinguishes a minimum from a field produced during a wait. With integer initial electric and magnetic words in thirds, a finite sequence of native face updates at $h=1/3$, their inverses and integer booked current shifts keeps every sharp coordinate in $\mathbb Z[1/3]$. Differences and sums of squares stay in the same ring. On the fixed radius-24 open chart, the exact minima at 27 of the 28 historical openings have a reduced denominator with a factor other than three. These exact values therefore cannot occur as the squared contrast of two such sharp preparations after any finite sequence of those operations. The exception, 48011972→48011971, gives one on its single booked seam. Its donor lies on the outer ring. This arithmetic argument gives no time-independent positive gap above the excluded values. A mean over copies, a limit, or a separately supplied rational field has its own preparation. [Exact opening minima](relaxed-potential.json)
