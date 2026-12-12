# A weighed source delays a pulse feature and turns its bearing inward

[Two equally fast light patterns](clock/README.md) respond differently to the source. A [material hand](clock/material/README.md) remains unchanged during three source exchanges. These controls separate the observed line shift from a common change of clock rate.

**Both receivers see a later falling edge and an inward turn when the measured source energy is higher.** The source can wait. Moving the launch by eight comparisons gives the same result. The calibrated optical signal changes before the falling edge, but the earliest arrival stays fixed. An independent magnetic pilot and the measured exchange energy predict the whole difference, including its dependence on the pulse.

[Leading and trailing edges](front/README.md) · [Release every contact and test a second path](all_contacts/README.md) · [Persistent energy](../../../row_26/vacuum_release/resonant/README.md)

[Source weighing](../metric/README.md) · [Light simulation](measure.py) · [Four signed means and clock counts](readings.json) · [Independent readings](test_stationary.py) · [Static calibration](static.py) · [Exact weights](weights.json) · [Motion test](../../../row_26/vacuum_release/resonant/motion/README.md)

## Same four stocks in both directions

Use the complete Level 4 sphere with full enrollment, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. These are commissioned calculations under c2 through c6.

At owners 256, 512, 768 and 1024 put labels $(1,5,2,3)$ for $L$ and $(1,2,5,3)$ for $R$. All other owners are vacant. The charge on the 512–768 exchange changes by $+4$ thirds at 512. Call the oriented electric write $k$. Give each word its own minimum Gauss field and c5 radiation vacuum. [Reflection](../../../row_26/vacuum_release/resonant/shell.py) interchanges the charge placements. Both electric squared norms are 4.17449275665. The two preparations $(L+sR)/\sqrt 2$, $s=-1,+1$, therefore keep their relative phase throughout any free wait with matter held. This assumes the registered electric phase with no extra sector splitting. It removes the [age ambiguity](../AGE.md) of a different preparation.

The odd exchange probabilities with no light are **0.9810428240861** for the antisymmetric preparation and **0.0189571759139** for the symmetric preparation. The difference $D=0.9620856481722$ is the higher-minus-lower work in unit-gap exchange units. All other means in the weighing agree because no other single exchange connects the two words.

* The optical transmitter borrows the common colour at 256. It takes a path through vacancies, circles the sending face and reverses the approach. Both words and all other stocks return. The outward and return writes on the approach cancel. The registered swaps verify both signed tours. No field step occurs during this commissioned launch. It leaves only the signed loop $C_i$ at face $i$.
* On pilot copies exchange 512 and 768 from the $L$ preparation. Read the magnetic change $G_j(n)$ at each station $j$ after $n$ c2 steps. Initial static gradients have zero curl. The six neighbours and the centre at each receiver are all unit-area faces.
* Choose **one** of the slots 0 through 47 uniformly and independently of the signal. At that slot apply the balanced exchange $(I+iS)/\sqrt 2$ on 512–768, including the seam write. Hold all other contacts. No gate time or final material outcome is selected in the receiver means. Send at slot 0 or 8 and follow 38 local comparisons. On fresh copies repeat with both tour orientations and both preparations. Keep the same gate window for the later launch.
* For a second pulse, follow the launch one link later by its opposite. For an amplitude test, circle twice before the first field step. A parked control omits the exchange. Removing the relative phase coherence gives the same magnetic means as the parked control for these inputs.

## What the receiving observers measure

Take half the difference of the two tour signs. At each channel linearly interpolate the first descending zero between two consecutive samples. Estimate the direction of propagation from the gradient of these seven arrival readings. The least-squares plane on the regular aperture gives the same direction as $\arg\sum_{j=0}^5 t_j e^{ij\pi/3}$ using the neighbouring times in rim order. This measures the motion of the specified feature of the pulse. It needs no triangulation using distant clocks.

| Pulse | Receiver | Higher minus lower crossing in local field steps | Change of bearing |
|---|---:|---:|---:|
| Single loop | 429 | +0.00242283 | +0.029463° |
| Single loop | 9 | +0.00242282 | −0.017199° |
| Loop and opposite | 429 | +0.00118783 | +0.024333° |
| Loop and opposite | 9 | +0.00118783 | −0.015166° |

Both signs of turn mean **toward the source**. An independent outgoing loop from the central face 0 gives −150° on both local axes. The source exchange pilot gives −155.240° at 429 and −150° at 9, after setting the leading polarity positive. The single-loop lower-work directions are −119.825° at 429 and +179.819° at 9. The higher-work directions have larger directional cosine toward the origin of each pilot. The test repeats that comparison on all three waveforms.

**An integer clock comparison.** Both single-loop zeroes are between 15 and 16. A receiver cannot resolve their difference by counting these two zero brackets. It can count from the first magnetic mark above $10^{-7}$, at 6, until the first downward crossing of a level fixed by the parked signal. Use the last positive sample before the parked zero as that level. For a single loop this is 0.0243519051764 at 15. The two preparations at 15 fall on opposite sides by about $2.63\times10^{-5}$. The higher preparation crosses at 16, the lower at 15. With the opposite second loop, the corresponding readings are 15 and 14.

Use a neutral upper and a vacancy on a separate receiver copy as the [booked exchange hand](../../pentagon_light/README.md#use-the-same-chart-and-name-the-signal). The calibration supplies one hand radian per local comparison. Read nine pairs of binary banks with $2^{22}$ simulated trials each. The two single-loop intervals from the first mark, in radians, are

| Receiver hand | Higher work | Lower work |
|---|---:|---:|
| 773–781 at 429 | 9.99243–10.00722 | 8.99292–9.00771 |
| 5–13 at 9 | 9.99298–10.00777 | 8.99235–9.00714 |

The 99% simultaneous intervals cover hand counts alone. The one-count difference depends on the calibrated threshold. It does **not** imply a one-count translation of the pulse. Magnetic means are computed and rounded to $10^{-13}$, with no detector shot-noise claim. Slopes at the three measured crossings exceed 0.009 per comparison in magnitude, giving below $6\times10^{-12}$ in interpolation error per channel from rounding. Finite sampling and the interpretation of the aperture gradient are separate limitations.

## Why a stationary response follows

Let $p_i(n)$ be the sum of past launch amplitudes convolved with $G_i$. For one positive loop it is $G_i(n)$. The [symmetric c2 transfer](../README.md#why-the-pilot-readings-suffice) gives the same phase at the exchange from this incident loop as the reciprocal pilot divided by $\kappa=18$. Write $u$ for the incident coherent displacement and $d$ for the exchange displacement. The two arms arrive with the same $u$. The overlap of the exchanged $L$ packet with the $R$ packet is

$$
 z=\langle W(d)u\mid u\rangle
 =e^{-\|d\|^2/2}e^{2i d\cdot\Im u}
 =D e^{i p_i(n)/18}.
$$

Squaring the balanced superposition in the outgoing $R$ sector gives $(1+s\Im z)/2$. For exposure $\epsilon$ the change from one half is multiplied by $\sin\epsilon$. The mean electric increment is the population change times $k$. The simulation computes both outgoing field coordinates, retains all outcomes, inserts these increments and runs the full Collider field step. The independent forecast uses the dark odd readings and the reciprocal pilots alone. For the tour-odd magnetic mean $B$,

$$
 48(B_{\rm higher}-B_{\rm lower})_j(t)
 =-D\sum_{n=0}^{t-1}\sin\!\left(p_i(n)/18\right)G_j(t-n).
$$

The response vanishes before launch. A gate during the wait has zero mean transfer. The sum is unchanged by moving both ends together while the window contains every contributing slot. The unperturbed front starts at 6. The central contrast first appears at 9, five links from 9 to the source and four from the source to 429, or in reverse order.

The right side is also the **first derivative at zero** for a weak release at every slot, even with all material contacts included. Each one-insertion term has the balanced transfer derivative. A single exchange ending in a word orthogonal to both initial words cannot contribute to the field mean to first order. A common later tour permutes words reversibly, preserving orthogonality. A diagonal material cost cannot write current. With a uniform superposition over the six colour permutations, additional overlapping exchanges have zero charge write. Only 512–768 survives. Finite repeated exchanges need higher orders. A source kept under continuous release for an unbounded wait is outside this argument.

## Does this give a common metric?

The later zeroes move by different amounts. At 429 the second and third single-loop lags are +0.00247836 and +0.00097159. Doubling the launch and dividing by two changes the magnetic mean at the centre of either aperture by more than $1.9\times10^{-8}$. A rigid translation and a purely linear light response each miss a reading. There is a stronger test even in the weak-light limit.

Let $A$ be the face areas, $L=C^TC$ the dual Laplacian, $h=1/3$ and $F=[(1-z)^2A+h^2zL]^{-1}$ as a formal series in the lag variable $z$. For a unit-area exterior port $i$ the bare column is $-hzFLe_i$. The source pilot is $-hzFC^Tk$ with $C^Tk=4(e_{289}-e_0)$. Allow arbitrary small, time-independent changes of all six face areas touched by the four owners and all ten internal dual bond gains. Ports and injection stay fixed. Between exterior ports $i,j$ the transfer derivative is

$$
 -\frac{(1-z)^2}{h}\left[F\{(1-z)^2\delta A+h^2z\delta L\}F\right]_{ji}.
$$

This follows by differentiating $-hzFL=[(1-z)^2FA-I]/h$. In contrast the weak-light, weak-exposure source derivative is

$$
 -\frac{D h^2 z^2}{18}\left[FC^Tk k^TCF\right]_{ji}.
$$

[Exact arithmetic](static.py) replaces $z$ by $45z$ and drops nonzero column factors. With launch at 9, the seven ports around 429 through link 16 give rank 15 for the 16 static changes. The 1–2 bond is dark by reflection. Adding the source column gives rank 16. [Integer combinations](weights.json) annihilate every static derivative and retain the source. A row $(j,n,w)$ acts on the measured coefficient at port $j$ and record $n$ with weight $w45^n$. Normalize by the sum of the absolute weights. The source column factor under the substitution is $-200D$.

| Last link | Predicted derivative per exposure and unit illumination | Single balanced exposure averaged over 48 slots |
|---|---:|---:|
| 10 | −3.31750 × 10⁻¹⁰ | −6.913 × 10⁻¹² |
| 16 | +4.03369 × 10⁻⁷ | +8.40289 × 10⁻⁹ |

The last column uses the actual rounded high-minus-low records, with rounding allowance $10^{-13}$ after normalization. The sine response predicts the finite signal. The rank result concerns the derivative only. It leaves extended geometry, changes outside the patch, memory and other effective descriptions open.

**OW-27.** The measured work predicts a stationary delay of a specified optical feature and an inward change of its bearing on the same setup. The exchange current explains both as scattering. A common gravitational delay or proper clock shift and a matching metric interpretation remain open. The exact test rules out the specified local static calibration as a complete explanation. It cannot bound contributions which cancel in the contrast.

## Replay from RER

Use the research Python environment and adjacent Collider checkout.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary
python -B -m "$m.measure" --verify
python -B -m "$m.static"
python -B -m pytest -p no:cacheprovider -q model/candidate_laws/reciprocal_seam/openwave/row_27/phase_source/stationary/test_stationary.py
~~~
