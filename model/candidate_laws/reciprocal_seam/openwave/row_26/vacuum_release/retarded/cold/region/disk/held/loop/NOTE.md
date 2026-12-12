# Holding a magnetic pattern with returning stocks

**The face observers see the same magnetic excess after every completed appointment.** The seam observers read zero excess electric field there. For the simplest source, the work stored in the field is $7/2$ in action units per comparison. A stock interferometer independently gives a phase advance of **$+7/2$ radians modulo $2\pi$** per hold. Removing the controller leaves a spreading pulse with a different free phase energy.

[Programme](program.py) · [Simulated means](readings.json) · [Checks](test_program.py) · [Design](../DESIGN.md) · [Two disks](../readings.json) · [Stress check](../stress/NOTE.md) · [Finite phase algebra](Loop.lean)

## Prepare and hold

Use [c2–c5](../../../../../../../../../SPEC.md) on the regular chart, with $h=1/3$, $\kappa=18$. All fields below are shifts from the same blank. Write the electric shift as $Cz$, with $C$ oriented face incidence, and the magnetic flux shift as $B$. Here $z,B$ are in raw units, **before** dividing by $\sqrt\kappa$ for the [disk reader](../../NOTE.md). Put $H=C^\top C$. One free comparison gives
$$
 B'=B-Hz/3,\qquad z'=z+B'/3 .
$$
Take any integer $f$ supported within three pitches and put $F=Hf$. Thus $F$ lives within four pitches and sums to zero. A booking with stream $v$ adds $Cv$ to the electric field. For the central test $f=\delta_0$, the flux is $+18$ at the centre, $-3$ at each neighbour and zero elsewhere. Reversing every circulation reverses all these shifts.

| Appointment | Free step first | Written stream | Final $(z,B)$ | Full exchanges for $\delta_0$ | Stored excess |
|---|---|---|---|---:|---:|
| Build | no | $-9f$ | $(-9f,0)$ | 118 | $9/2$ |
| Trim | yes | $9f-F$ | $(0,3F)$ | 286 | $7/2$ |
| Hold, repeated $n$ times | yes | $-F$ | $(0,3F)$ | 316 | $7/2$ |
| Begin removal | no | $9f$ | $(9f,3F)$ | 118 | $9/2$ |
| Close | yes | $-9f$ | $(0,0)$ | 118 | $0$ |

These identities follow by substitution. They use $n+2$ **forward** field comparisons. The owners of the central face and their neighbours compare records at the same c3 count, just after trim and after each hold. The continuing record programme, full enrollment and serial bookings with no field step inside one appointment are supplied, as in the [returning clock](../../../../../../../../row_27/pentagon_light/return_clock/README.md). No two simultaneous swaps share a stock. The 316 exchanges are not 316 c3 ticks. Individual booked moves can advance a material hand. The schedule is a commissioned comparison, separate from the primary settlement and the single sibling proposal of the production reader. No sphere archive enters.

For the disk experiment take the two opposite signs with equal small probability and otherwise run the blank. Withhold the programme, sign and intermediate trajectories from the receiver. An observer who recorded the appointments has a different algebra. The c5 covariance on every arm returns to the blank covariance since linear kicks change means and the free step preserves c5. Thus the displaced mixture is stationary **at the sampled instants**. On removal of the holding current alone, the next free step still gives $B=3F$ but gives $z=F$. One further step gives $B=3F-HF/3$. The [edge replay](test_program.py) reads the centre dropping from 18 to 4. A flux test one comparison too early misses the release.

## How the bookings are made

Owner labels are three times their axial coordinates in face pitches. Put the lower weak single at $(19,1)$ and three colours at its neighbours $(17,2),(20,-1),(20,2)$. All other stocks are upper weak singles of charge zero. The first colour is the travelling tag. The charge readings sum to $-3+1+1+1=0$. The common initial field has one unit outward at each colour toward the lower and zero on other edges. This is a gradient with precisely these divergences. It remains fixed between tours and cancels in work differences. The marker, compensators and paths fit inside cut 8.

For each required face, let $a,b$ be its first two successive vertices in the [chart orientation](../../../../../release/mesh.py). Bring the tag to $b$ on an enrolled path avoiding the lower, the other two colours and the parking site $(16,1)$. The other ring stocks are now neutral. The [full exchange](../../../../../../../../../electric.py) on $a,b$ writes $Q_b-Q_a=+1$ in that direction. Exchange those endpoints again via the other five edges, walking all five and undoing the first four in reverse. This restores every stock by identity. The current closes, is supported on that ring and equals $+1$ on its first edge. It is the full positive face column. Reverse the ten bookings for its negative. Repeat, then undo the access path. Its own writes cancel.

This is the [closed exchange construction](../../../../../../../../row_13/gradient_release/CYCLES.md) on a single hexagon. The [replay](program.py) checks the 49 exchange columns against the pinned Collider kernel, both signs on all 61 faces, actual seam adjacency, stock identities and the complete edge currents. By concatenation it covers every integer combination in the design. The same formal permutation on a parked tag gives zero current since every moving stock then has charge zero. A second null replaces each ten-booking lap by ten crossings of the first edge, five out and back. This retains the number of appointments and restores every label and field. Copying an intermediate label would invalidate the coherent phase test.

For the [wider smooth integer patterns](../smooth.py) move the tag star and parking site out by $\max(0,s-3)$ face pitches along the first axis at width $s$. Equivalently translate the requested faces oppositely in the compiler. This keeps every target ring clear of the parked stocks. The replay checks one lap of either sign at each used address and compiles the multiplicities as repeat counts. A coefficient $k$ on a face reached by $d$ access exchanges costs $2d+10|k|$ exchanges for $k\ne0$. At width 5 the hold costs **67,986,616** exchanges. At width 15 it costs **468,244,188,820**. The repeated blocks are verified by composition, without running that many individual exchanges. The schedule supplies arbitrarily many serial bookings between field steps. These counts are costs of this construction, with no throughput or optimality claim.

## Work and phase of one hold

The field's local conserved quadratic work is
$$
 W(z,B)=\frac{\|Cz\|^2+\|B\|^2-B^\top H z/3}{108}.
$$
It gives $W(0,3F)=\|F\|^2/12=W(F,3F)$. Thus each holding current supplies **zero net change** of this work over a completed hold. The controller still imposes an impulse $-CF$ every comparison. For $f=\delta_0$ the intermediate field work goes as much as $11/54$ above the starting value during a positive hold, and $1/9$ during its reversal. The replay sums the exact change on an edge of flux $e$ receiving increment $k$, namely $[3(2ek+k^2)-k(CB)_{\rm edge}]/324$. It counts each actual booking. The opposing static gradient does not meet the used paths. These costs concern the field alone. The work reservoir, mechanical stresses and timing of the controller are additional.

On the mean-zero transverse modes $[z_i,B_j]=i\kappa(\delta_{ij}-1/N_{\rm faces})$. Let $D(v,b)=\exp[i(b\cdot z-v\cdot B)/\kappa]$ translate the two means and let $U$ implement the free step. Constants in $v$ drop out. Put $x=(0,3F)$. Then
$$
 D(-F,0)UD(x)
 =D(-F,0)D(F,3F)U
 =e^{+i\|F\|^2/12}D(x)U .
$$
Indeed $D(v,0)D(w,b)$ has phase $-v\cdot b/(2\kappa)$ relative to $D(v+w,b)$. This establishes the sign for the active ket against the reference bra. An independent check uses the electric shear followed by the magnetic shear $\exp[-ih\|B\|^2/(2\kappa)]$. Conjugating by $D(x)$ sends $B$ to $B+3F$. The magnetic shear supplies the constant phase $-W$, the current $D(-F,0)$ supplies $+2W$, and their linear terms cancel. The [tests](test_program.py) exponentiate both shears on a truncated oscillator.

The [Lean proof](Loop.lean) checks the free invariant, exact hold for all repeat counts, complete return phase and cancellation in the two shears on a real mode. The Weyl product rule and physical bookings are separate inputs.

The measured phase belongs to the **combined** operation. Its positive sign and its magnitude equal to the local work do not establish a free generator for the source. For the same central displacement the [free mode clock](../../SUPPORT.md) gives $4.08267335$, while the [two-disk estimates](../readings.json) give $4.08169995$ and $4.06019214$. Neither disk result agrees with the held phase magnitude to 5%.

## Make the relative phase visible

A lone driven arm has no measurable overall phase. On separate calibration copies split the tag coherently between its home and the parking site, including the electric shift of that one seam. Run the same bookings in both arms and close the pattern before recombining. The parked tag never enters a booked path. Use the [two material quadratures](../../../../../../../../row_02/dressed_charge/ECHO.md) on matched copies, choosing the analyzer convention that returns
$$
 Z_n=\langle{\rm parked}|{\rm active}\rangle,\qquad
 p_x=(1+\Re Z_n)/2,\qquad p_y=(1+\Im Z_n)/2 .
$$
Both binary outcomes count. No field selection is needed. The coherent split, phase reference, erasure of all path information and absence of extra branch-dependent controller phases are apparatus assumptions. If the path is copied, both means instead become $1/2$.

Take the same two readings on the retraced control, $Z_n^0$. The entire active displacement closes. Every free comparison and the parked history, including the split's static energy difference, are common to the calibration. Thus
$$
 \frac{Z_n}{Z_n^0}
 =\exp\left(i\left[(n+1)\frac{\|F\|^2}{12}
                 -\frac{18\,f^\top F}{12}\right]\right).
$$
To check the constant, trim contributes $-(9f-F)\cdot F/12$, beginning removal contributes $-9f\cdot F/12$, and the first and last writes meet zero magnetic shift. Dividing this ratio at consecutive $n$ leaves $e^{iW}$ exactly. Reversal retains the phase and reverses the magnetic reports. For the central case the closed phase is $-11/2+7n/2$. The principal increment is $-2.78318531$ radians. The independent flux measurement sets the turn branch. Fringe data alone allow any multiple of $2\pi$.

The [counts](readings.json) evaluate the active history by separate c5 mode rotations and real displacement additions. For period $P$, each nonconstant mode has $H$ eigenvalue $\lambda$, $\theta=2\arcsin(\sqrt\lambda/6)$ and $\Omega=3\sin\theta$. A central unit stream adds $\sqrt{\lambda/(36\Omega)}/P$ and the free step multiplies by $e^{-i\theta}$. For the split write $k$ on the parking seam let $d_j^2=|(C^\top k)_j|^2/(36\lambda_j\Omega_j)$ in orthonormal modes. The reference is
$$
 Z_n^0=\exp\left[i(n+2)\frac{1-\sum_j36\Omega_j d_j^2}{108}
      +\sum_j d_j^2(e^{i(n+2)\theta_j}-1)\right].
$$
The first numerator is the part of the unit split's squared norm outside the circulating modes. The split edge has no initial gradient there. This uses the c4 seam phase convention, including the static sector. The second term is the reversed-order displaced vacuum overlap. The reference is nonzero at every finite delay.

| Holds | Reference $p_x$ | Reference $p_y$ | Active $p_x$ | Active $p_y$ |
|---:|---:|---:|---:|---:|
| 0 | 0.997736 | 0.508194 | 0.846949 | 0.856979 |
| 1 | 0.996426 | 0.510500 | 0.302961 | 0.044232 |
| 2 | 0.996187 | 0.512279 | 0.522850 | 0.995813 |
| 5 | 0.997931 | 0.521805 | 0.931881 | 0.251224 |

Both periods 192 and 384 give these rounded means. For the eight probabilities at 0 and 1, an error at most $0.002$ in each gives less than $0.023$ radians error in the four-phase difference since each visibility exceeds $0.992$. Under independent Bernoulli sampling, one million trials per mean would miss that tolerance with probability at most $16e^{-8}$ by Hoeffding and a union bound. This is a resolution forecast. The replay computes ensemble means.

The source is stationary under the specified driven comparison. No stationarity of a fixed-volume entropy or isolated mass follows from the closed current circuit. A gravity implication still needs the controller included where applicable and a link to the same observers' calibrated range and release readings.

From RER with Node, the sibling Collider checkout and Python with NumPy and SciPy, run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop
python3 -B -W error -m "$p.program" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/held/loop
f="$PWD/model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/region/disk/held/loop/Loop.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
