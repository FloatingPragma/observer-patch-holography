# A held disk changes the arrival time and the bearing through one charged loop

**Two outside observers record a later pulse and a turn toward the centre.** Reversing the holding currents gives the same changes. Moving the material encounter outside the magnetic pattern removes both changes. The result is coherent scattering by a specific apparatus at the source. It gives a way to distinguish that effect from propagation on a common exterior geometry.

[Replay](lens.py) · [Readings](readings.json) · [Gate and field checks](test_lens.py) · [Charged hold and work](../../../../row_26/vacuum_release/retarded/cold/region/disk/held/loop/NOTE.md) · [Empty-chart calibration](../direct/triangle/NOTE.md)

## One source, one encounter, the same signal

On the regular chart of period 384 use the central [OW-26 hold](../../../../row_26/vacuum_release/retarded/cold/region/disk/held/loop/NOTE.md) with $f=\pm\delta_0$, $F=Hf$, $H=C^\top C$. Each hold ends with electric shift zero and magnetic shift $3F$. The excess field work is $42/12=7/2$ per occupied preparation. The blank uses retraced tours, the same charged stocks and the same comparison schedule. Take the total probability of the two opposite signs to be $p$, split equally, otherwise blank. Neither the source sign nor the schedule of the charged encounter is passed to the receiver.

The emitting row S at axial second coordinate $-24$ sends a unit electric circulation on each of its 384 faces at count zero. Repeat with all pilot signs reversed. These are closed integer tours, using the same tag and returning it before the next operation. The restored stocks and static gradient are common to the comparisons. The signal received is half the difference in magnetic means between the two pilot signs. The chart's horizontal direction is $(1,0)$ and its second basis vector is $(1/2,\sqrt3/2)$. The emitter spans the row. It illuminates the centre.

Place the two main receivers at Cartesian $(\pm18,\sqrt3)$ in face pitches. Other pairs use 20 and 24 instead of 18. Each reads its face and its six neighbours on a continuing record programme, using c3 to pair the count with emission and c6 to count local records. Compare the same 333 records from launch, including zero. Repeat with launch eight comparisons later in the same hold. The position of the aperture, the time filter and the paired schedule are supplied. No material stations fill the intervening region.

Add exactly one material encounter to each copy. Draw its slot uniformly from counts 0 through 351, after the hold and any pilot launch at that count. Apply the same rule to the blank. Keep both outcomes. The hold continues on its prescribed currents. The magnetic displacement at each scheduled reading is stationary **in the unprobed calibration**. The pilot and encounter can disturb it. The exact timing result below uses no renewal or weak approximation to the encounter.

## What the charged tag does

Use the hold's colour tag at the second vertex L of the central ring and its external neighbour R. The other stocks on the ring and R begin as uncharged upper singles. Bring the colour to L by the hold's access path. With c2 paused, use a balanced direct swap across LR, then a [paired port pulse](../../../../row_26/vacuum_release/retarded/clock_pair/meter/NOTE.md#local-pulses-and-unconditional-transfer) at L. The tag is the colour along port zero. Three standard pulses at each of that port and its antipode multiply this colour by 1 and the upper by $-i$. In the order basis dressed by the electric write of the direct swap, the splitter is
$$
 P=\operatorname{diag}(1,-i)(I+iX)/\sqrt2 .
$$
Its first column is $(1,1)^\top/\sqrt2$. Common phases are omitted. Do not read which order is present.

1. Run $w$ full laps of the hold's ten-exchange ring word. In the first order L holds the colour, and the word writes $w C_0$ while restoring every stock. In the second order L holds an upper and the write vanishes. Thus the word is $W=\operatorname{diag}(e^{-iw\Phi_0/\kappa},1)$, with $\Phi_0$ the measured central flux, $\kappa=18$.
2. Apply another balanced direct swap, undo the laps, then undo the splitter. Read the order. If R holds the colour, swap it back across LR. Undo the access path in either case. This last conditional reset of the charge is a booked detector operation. No order is discarded.
3. Return to the same field schedule. Subsequent holding currents are fixed. The detector uses no knowledge of the pilot sign or of the magnetic field.

With $\alpha=w\Phi_0/\kappa$, the first column of $P^\dagger W^\dagger(I+iX)WP/\sqrt2$ gives the two field operators after reset,
$$
 K_0=(1+i\cos\alpha)/\sqrt2,\qquad K_1=i\sin\alpha/\sqrt2 .
$$
Their squared norms sum to the identity. Since $[E,\Phi_0]=i\kappa C_0$, the unconditional increment is
$$
 \sum_j K_j^\dagger E K_j-E=\tfrac w2 C_0\sin\alpha,\qquad
 \sum_j K_j^\dagger B K_j=B .
$$
A different sign on the outgoing order basis has no effect. The [checks](test_lens.py) verify each electric write, the port action and the current by differentiating the full two-order unitary.

The central holding phase per turn is $+1$ or $-1$. We use two turns, the first positive integer winding for which the derivative of the sine reverses at those phases. The one-turn control is retained. Let $L$ be the one-turn c5 visibility. At Fourier stiffness $\lambda$, the variance of $\Phi/\kappa$ has weight $\sqrt{\lambda/(1-\lambda/36)}/36$. Averaging over the chart, including a zero weight for the constant mode, gives $L=\exp(-\mathrm{Var}/2)=0.964147986$. In the dark, a two-turn encounter switches the order with probability $(1-L^{16}\cos(4\bar\Phi/\kappa))/4$. It gives 0.110608 on blank, 0.341113 at the centre and 0.140453 on a neighbouring face.

## From the incident reading to both comparisons

Let $u_n$ be the signed incident magnetic mean at the contact, measured on no-encounter copies. Each candidate first encounter sees the c5 Gaussian displaced by $3F_0\pm u_n$. Subtracting the pilot signs gives the exact tagged current in units of the face circulation,
$$
 j_n(F_0)=\frac{w L^{w^2}}2
          \cos(3w F_0/\kappa)\sin(w u_n/\kappa).
$$
This is even in the holding sign and in the winding direction. For the mixture the current is $(1-p)j_n(0)+p j_n(6)$. If $G_j(t)$ is the magnetic response at face $j$ to one unit circulation at the centre, its mean signed trace is
$$
 b_j(t)=b_j^{\rm free}(t)+
 \frac{1}{352}\sum_{0\le n<t}G_j(t-n)j_n .
$$
This formula holds through count 351. There is one draw per trial, so the incident wave is always the undisturbed one. No second encounter sees the scattered field. The replay propagates the direct pulse by the row recurrence and $G$ by the full triangular recurrence. The [independent check](test_lens.py) advances the 384 by 384 electric and magnetic arrays, with the expected current applied at every count. The two readings agree within $10^{-9}$ comparison and $10^{-11}$ radian. These tolerances concern computation alone.

Use the causal filter with weights $[1-(2n/D-1)^2]^6$ at $0\le n\le D$, zero elsewhere. Apply it to each magnetic trace **after** the pilot comparison. Let $m$ denote the filtered trace on the centre of a receiving aperture. The receiver measures
$$
 T=\frac{\sum n m_n^2}{\sum m_n^2},\qquad
 V=-\sum_n \dot m_n\,\frac{\sum_i e_i m_{n,i}}3,\qquad
 \theta=\operatorname{atan2}(V_x,V_y)
$$
with the six local step directions $e_i$ and neighbour readings $m_{n,i}$. Use centred differences in time, one-sided at the endpoints. $V$ points along the direction of propagation for a locally planar wave. Positive angle is toward increasing $x$. A second angle check projects the horizontal difference onto the derivative of the free pulse, normalized for travel at $c=1/\sqrt6$. The tests recover a unit delay and injected tilts of both signs on that comparison.

The table compares a fully held source against blank, **both with the same material appointment**. At positive $x$ a negative change turns toward the axis. The mirrored receiver gets the same timing change and the opposite angular change.

| $x$ | Filter $D$ | Change in centroid, comparisons | Change in bearing, radians |
|---:|---:|---:|---:|
| 18 | 260 | $+1.21083\times10^{-5}$ | $-1.34652\times10^{-6}$ |
| 18 | 280 | $+1.84484\times10^{-5}$ | $-1.16521\times10^{-6}$ |
| 20 | 280 | $+7.23510\times10^{-6}$ | $-1.15961\times10^{-6}$ |
| 24 | 280 | $-1.26761\times10^{-5}$ | $-1.03320\times10^{-6}$ |
| 18 | 140 | $-6.81081\times10^{-5}$ | $-1.20719\times10^{-6}$ |

At $x=18,D=280$ the blank centroid is 195.177956 comparisons. The derivative at $p=0$ is $+1.84483\times10^{-5}$ comparisons per unit $p$. Against an untouched passage the held pulse is still later by $5.42123\times10^{-6}$ comparisons with an inward angle of $3.42405\times10^{-7}$ radians. Launching eight counts later changes neither comparison. These are centroids of simulated ensemble signals. No claim of fractional single-shot clock resolution follows.

## What the controls decide

With **one turn** the absolute held angle points outward at $x=18,D=280$ and the arrival precedes untouched passage. For two turns, shortening the filter or moving the receiver can reverse the timing contrast. The width and position comparisons are exploratory. An angle of a scattered field is different from an identification of one geodesic. The delay is a change of the intensity centroid, with no inferred shift of the first causal front.

The same material instrument at $(3,0)$ sees a nonzero pilot and zero holding contrast. This has a stronger explanation. Write $D$ for the fixed displacement with electric shift zero and magnetic shift $3Hf$. It can be implemented up to phase by $\exp(i3(Cf)\cdot E/\kappa)$. Its support in electric seams is compact. The [one-hold identity](../../../../row_26/vacuum_release/retarded/cold/region/disk/held/loop/NOTE.md#work-and-phase-of-one-hold) intertwines the held step and the free step by $D$, up to a scalar phase. At completed holds, electric readings commute with $D$. Fluxes outside $\mathrm{supp}(Hf)$ and charged swaps on seams outside $\mathrm{supp}(Cf)$ commute too. Composing any such exterior instruments therefore leaves their joint outcome probabilities unchanged, even for repeated or adaptive measurements. This requires the holding program to implement its prescribed translations on every tested branch, no access to the program or intermediate steps, and a classical choice of source arm. Comparing coherent control branches can reveal the scalar phase. The central encounter deliberately visits the support.

The experiment establishes a sign-even response to a held, independently weighed pattern through one material interaction. Its magnitude depends on the winding, timing window and incidence. The stationary sampled source, detector reset, c3 pairing and charged bookings are supplied. A physical gravitational clock comparison or common exterior metric still requires an independent identification.

From RER run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.held
python3 -B -W error -m "$m.lens" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/held
~~~
