# Which receiver must take the momentum?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** In the [704 pulse settings](FIVE.md) the six ring observers can each identify two consecutive entries, one involving each neighbour. On all 352 first reads the complete comparison fits between the response at 23 and receipt $K+1$ at 19 in the sense specified below. On all 352 first blanks it does not. The comparison follows the selected read, even when the signal is dark.

If these contacts transfer positive lightlike momentum, the stationary and freely expanding [flat descriptions](ORDER.md) both predict that somewhere on the ring the **combined signal impulse** has magnitude at least **half** the sum of its two signal momentum magnitudes. This bound needs no angle dictionary, equal signal energies, common clock or flight fraction. The fraction follows from a closed path of six and the stated momentum assumptions for any books. What the records test is whether all six pairs exist within the specified deadline. The interpretation as lightlike momentum is open. Book credit is measured in jobs.

[Replay](kicks.py) · [Angular bound](HEX.md) · [Spend one job earlier](BEAM.md) · [The three-frame prediction](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md#a-measurement-the-fit-predicts)

## Which contacts the observers can match

Take the oriented ring $8,21,38,23,10,3$. Keep sponsors 19 and 40 and their 600-unit purchases. Use the same shifts $s$, choices, routes, priorities, grants and observers as in [the first pulse comparison](FIVE.md#one-source-tag-and-six-local-marks). At 23 use the **end** of the four-entry test after receipt $117+6s$ as the tag, whether bright or dark. At 19 put $K=42+2s$ and count on its own receipt clock. The tag first enters the matched past of 19 at $K-1$.

* Order local entries as recorded and match each directed issue to its receipt on that door by occurrence. Follow the tag forward to the first local entry reached at each observer, including the tag itself at 23. Follow each of 19's receipts backwards to identify the events in its past. The observers pool their signed books to perform this comparison. Past membership need not give 19 a copy of an entire book.
* At each ring station take two consecutive entries involving opposite neighbours on the cycle. Require a preceding and following entry on distinct earlier and later dates. This includes the complete local batches at the two entries. Exclude local grants at either boundary and between the entries. For the batch test use the [fitted electronics](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md#what-is-fixed). The fit serves to group simultaneous entries locally. It supplies no proper time or impulse measurement.
* Require **both ends** of each contact to be strictly later on their respective books than the local batch first reached from the tag. Take the earliest receipt at 19 whose past includes all four endpoints, and then the earliest eligible local pair by position in a tie. The earliest joint receipt is the maximum of these six individual deadlines. No search over a common time coordinate is needed. The code uses the fitted dates to sort the directed graph and propagates reachability only along book order and matched contacts.

Write $a,b$ for a payment to the preceding or following neighbour in the ring and $A,B$ for a receipt from that neighbour. Positions below count **completed local entries before the pair**. Put $m=124+6s+g$, where $g=1$ for the gap-one preparation and zero for gap three.

| Station | Position | Pair | First receipt at 19 covering both contacts |
|---|---:|---|---|
| 8 | $246+12s$ | $ba$ | $K+1$ |
| 21 | $125+6s$ | $Ab$ | $K+1$ |
| 38 | $125+6s$ | $Ab$ | $K+1$ |
| 23, first read | $242+12s$ | $ba$ | $K+1$ |
| 10 | $m$ | $BA$ ordinary, $AB$ reversed | $K+1$ |
| 3 | $m$ | $Ba$ | $K+1$ |

The first payment at 8 is the arrival at 21. The second is the arrival at 3. The departures in those two pairs reach 38 and 10 in the selected pairs. The pair at 23 need not be the delivery of either of those departures. Each pair at 8, 23 and 10 occupies one fitted batch. The other three use two batches.

For example in the direct unshifted bright preparation, the 10 pair follows 125 entries. Allowing later entries **in** a first reached batch instead can select an earlier pair at 10. On all 88 ordinary-priority bright settings its second contact reaches 3 in the same batch as another arrival that places the tag in 3's past. Reversing priority changes the local ordering of those arrivals. The stricter test discards this ambiguity. The joint deadline is unchanged on all 704 settings.

## A preparation control

With first read selected, 176 bright and 176 dark cases have the same joint deadline. With first blank, only 23 is missing at $K+1$. The following table gives the earliest excess over $K$ for that station. The choices are the same three probe choices used in the archived experiment. The comparisons are retrospective.

| Schedule with first blank | Earliest additional receipts |
|---|---|
| Regular spacing $n$, first later read at zero-based probe $i$ | $2ni+1$ |
| Uneven, first later read at probe 1 or 2 | 5 or 17 respectively |
| Staggered, any later choices | 10 |
| All blank, regular or uneven | No eligible pair after the tag in the book |

In total the additional counts $1,5,7,9,10,11,13,17$ occur $352,64,32,48,64,16,32,32$ times respectively. The remaining 64 trials have no such pair. Every trial has a pair at each observer if the tag requirement is dropped. The [spare at 23](BEAM.md) and the excess at 19 are different readings from this six-station comparison.

## Why the missing momentum is at least half

Assume direct massless signals, positive energies $E_1,E_2$ measured in the local frame with light speed one, and the same body and inertial frame over each tested pair. Let $n_1,n_2$ be outward unit bearings to the neighbours with smaller included angle $\alpha_i$. A departure takes away momentum $E n$. An arrival brings in momentum $-E n$. Both therefore contribute with the same sign to the change of the local body's momentum. The two transfers require the magnitude
$$
 P_i=|E_1 n_1+E_2 n_2|,\qquad
 \frac{P_i^2}{(E_1+E_2)^2}
 =1-\frac{4E_1E_2}{(E_1+E_2)^2}\sin^2(\alpha_i/2)
 \ \ge\ \cos^2(\alpha_i/2).
$$
For a body at rest at both cuts, other forces or exchanges must supply that vector in compensation. For an isolated body the two signals give the impulse instead, provided the specified directions and energies hold in that frame. The comparison concerns the total momentum including any internal reservoir. With partial compensation the recoil and the compensating impulse can each be smaller than the bound. A support can deliver impulse without corresponding work. A grant-free interval does not exclude external forces.

For stationary observers in Euclidean space, the smaller angles of a closed six-edge path sum to at most $4\pi$. Triangulate from one vertex and use the triangle inequality for angles on each vertex's sky. This argument applies to a spatial or self-crossing path. Coincident nonadjacent positions follow by approximation. Hence some angle is at most $120^\circ$.

For inertial rays from one launch event the sky at $i$ consists of tangent directions in the hyperboloid of velocities. In its rest frame an adjacent ray moves radially from launch. Its incoming and outgoing bearings are therefore the same outward direction. Given any lower bound $L>0$ on the adjacent relative rapidities, the [six-angle inequality](HEX.md) gives
$$
 \max_i\frac{P_i}{E_{1,i}+E_{2,i}}
 \ \ge\ \sqrt{1-\frac{3}{4\cosh^2(L/2)}}>\tfrac12 .
$$
This also works for unequal rapidities. For the flat expanding fit with common age ratio $q$, take $L=\log q$. A regular polygon with equal local energies saturates the geometric fraction. The uniform half is sharp in the stationary example and in the limit of arbitrarily small rapidities. A bound $r$ on all six fractions, $1/2\le r<1$, gives $\min\ell_i\le2\operatorname{arcosh}[\sqrt3/(2\sqrt{1-r^2})]$. For common age ratio this gives an upper bound on $q$. Determining $q$ itself requires saturation or an independent measurement.

The sky result requires neither the installed twelve-port angles nor a choice of effective physical bearing for each numbered door. On the extra [regular gateway assignment](../../openwave/recoil_comparison/GATEWAYS.md) every pair of distinct doors has cosine $1/\sqrt5$, so the corresponding lower fraction is $\sqrt{(1+1/\sqrt5)/2}$ at **every** selected pair. This would be a different geometry from the stationary regular hexagon. The installed labels alone do not decide between them.

## Three local tidal readings

Can the two **arrivals** at 10 carry stress in the [one-plane description at 19](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md#a-measurement-the-fit-predicts)? This is an extension of that local fit. Check first whether 10 receives the two pulses from 3 and 23 **at the same event** with distinct propagation directions. An entry in the same fitted batch by itself establishes neither. Locate the comparison away from discontinuities. Alternatively average the following pointwise test over a common region with the same transported frames, nonnegative weights and a matched source measurement.

Use an orthonormal frame of 10 with time axis $t$ and proposed pilot direction $z$. Measure the negative traces $T_j=-\operatorname{tr}K_j$ of free relative acceleration per separation at that event in the three frames
$$
 V_0=t,\qquad V_\pm=(5t\pm4z)/3 .
$$
Each group uses its own calibrated proper clock, rulers and freely falling triad. Match the event and units before taking the combination. If geodesic deviation gives $T_j=R(V_j,V_j)$, bilinearity alone gives
$$
 N=\frac9{160}(9T_++T_--10T_0)=R(t+z,t+z).
$$
This cancels every term proportional to the metric, including a cosmological term in Einstein's equation. A plane null source travelling along $z$ gives $T_+=T_0/9$, $T_-=9T_0$ for its contribution. Both that fit and the flat control predict **$N=0$** in the absence of other contributions. This comparison needs no intensity scale. Two of these three readings alone leave $N$ free for a general Ricci tensor. Indeed $R(t+v z,t+v z)$ can change by any multiple of $(v-v_1)(v-v_2)$ while the two measured values at $v_1,v_2$ stay fixed. Both speeds are strictly subluminal.

Suppose instead the **same arrivals** are two overlapping, independently measured streams with additive stress
$\sum_i \rho_i(t+e_i)\otimes(t+e_i)$, $\rho_i>0$ in 10's frame, $e_i$ unit propagation directions, with no other negative contribution in this null direction. On the Einstein branch with fixed $\kappa>0$,
$$
 N\ \ge\ \kappa\sum_{i=1}^2 \rho_i(1-e_i\cdot z)^2
 \ \ge\ \kappa\frac{\rho_1\rho_2}{\rho_1+\rho_2}
          [2-2\cos(\alpha/2)]^2 ,
$$
where $\alpha$ is the measured angle between the streams. Use weighted Cauchy on the two deficits and $|e_1+e_2|=2\cos(\alpha/2)$. If both directions are transverse to $z$, the first bound gives $\kappa(\rho_1+\rho_2)$. For any distinct directions even a change of pilot axis cannot restore the pure plane prediction. This excludes that extension under the stated premises. It leaves open a local plane confined to 19, distinct events, coherent fields with cross terms, and signals with negligible stress.

For trace errors bounded by $\epsilon_j$ the error on $N$ is at most $9(9\epsilon_++\epsilon_-+10\epsilon_0)/160$. Include errors in the relative velocities, event matching, units and averaging separately. Compare with a lower bound from independent source readings and fixed coupling. A blank control checks the offset. A zero contrast alone cannot select the flat geometry. [The replay](kicks.py) checks the exact coefficients on each independent component, a plane, transverse stress and the metric. No proper accelerations, densities or measured angles are in these acquisitions.
