# One unsteered pulse reaches a receiver from two directions

The transmitter writes one electric loop. In a five-sector neighbourhood the receiver resolves two incoming directions. The independent polygon survey predicts **30°** between them. Moving the two stations reverses which image arrives first. The receiver times the gap on its own material hand. A separate detector using only its seven magnetic channels confirms the second direction on two new placements.

[The held third signal](differential/NOTE.md) arrives 28 hand radians after the simultaneous direct peaks. Its bearing and integrated strength distinguish diffraction from an extra delay along either image direction.

**OW-27 · Partial locally for conical lensing. Expected OpenWave mark 🚧. HOLD.** The measured geometry is a feature of this fully enrolled screen. No experiment here ties the deficit to a weighed body. The gap between images is geometric. There is no residual gravitational delay relative to the two predicted lengths. [Independent assessment](AUDIT.md) · [Passive clocks](../proper_frequency/README.md)

[Plan](DESIGN.md) · [Aperture](reader.py) · [Flights](measure.py) · [Seven magnetic records](ports.npz) · [Clocks and angles](readings.json) · [Two-front proof](LIMIT.md) · [Exact operator identity](Midpoint.lean) · [Checks](test_images.py)

## Same geometry for the ordinary and held trials

Use [Reciprocal Seam](../../../../SPEC.md) c2, c3 and c6. Use the [polygon and reciprocal pulse](../README.md) measured on the full Level 4 chart of release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The earlier controls identify five sectors at face 0 and six at 152. The [earlier two paths](../geodesic/README.md) used repeaters. Remove every intervening emitter. Time a lobe of a single received pulse. The first nonzero lattice walk can order the paths differently.

These are **new simulations**, conditional on full enrollment. They are not archived Level 202 sightings. All banks fit on a single Level 11 subdivision with $K=2048$ pitches per parent edge. Use one old vertex as the pole. Use the vertex at barycentric counts $(682,683,683)$ in a parent triangle as the ordinary centre. A ring $k$ in an $m$-sector fan has $mk$ sites numbered from a chosen seam. The transmitter is $(r,b)$ and the receiving station is $(r,3r-b)$. Its six adjacent listeners send their signed records tagged by the same appointments. On the ordinary fan take the second comparison station $(r,4r-b)$ as well. Its local axes are indexed one sector back to match the receiver. Each trial uses separate copies and a single emitter. The ordinary sites lie in the same sphere as the cone. The largest causal calculation reaches at most ring 631, inside both fans. More generally a walk visiting ring $j$ and ending at or next to the receiver needs at least $2(j-r)-1$ steps. The other vertices and the numerical truncation cannot affect the records. This replaces a full sphere simulation by two finite dependencies of the identical update.

The source is one positive circulation with electric coefficient one and zero initial magnetic field. For each face the [finite solver](fan.cpp) advances the circulation coefficient by
$$
 f_{n+1}=\tfrac43 f_n-f_{n-1}+\tfrac{6}{9d}\sum_{j\sim i}f_n(j),\qquad
 B_n=3(f_n-f_{n-1}),\quad f_{-1}=f_0,
$$
where $d$ is the local degree and the sum is over neighbours of that face. This is the c2 step after eliminating one variable. Aperture readings on the Level 4 overlap agree with the separate Collider edge update within $3\times10^{-17}$. Advancing $B$ directly instead changes the 144-ring records by less than $4\times10^{-17}$ in binary64. These are numerical cross-checks. The stored counters round simulated means to $10^{-10}$ and do not represent the precision of a single shot.

## What arrived?

A common temporal filter and fixed threshold identify the first positive lobe. Correlate the local spatial differences with the centre's time derivative. This gives the incident bearing. For the second bearing subtract the ordinary counterpart closest in arrival time, with no temporal shift, gain or bearing adjustment. The second ordinary waveform is withheld from the estimate. The angular reading is differential because the first image continues ringing. A material exchange hand at the destination brackets the gap on fresh trials with 33 positions and $2^{22}$ simulated shots per setting. The time between the two matched features is independent of the unknown hand origin. Equal c3 record counts and the hand rate are commissioned calibrations.

| Offset on ring 144 | First and excess appointments | Signed split in degrees | Predicted hand gap | Simulated hand gap |
|---|---|---:|---:|---:|
| 24 | 606, 641 | +29.9866 | 35.7250 | 34.9948–35.0073 |
| 48 | 584, 606 | −30.5954 | 23.0627 | 21.9931–22.0057 |

The forecast is $\sqrt6\,|2r-b-\sqrt3 r|$. The [derivation](LIMIT.md) gives two locally straight lifts and speed $1/\sqrt6$ from the mesh. On finite pulses the clock intervals exclude the ideal point arrival gaps. The offsets of 0.73 and 1.06 radians are within the prespecified two-radian tolerance. The 99% simultaneous intervals cover the hand sampling only. The finite filters, tails, dispersion and possible contributions through the pole are separate. Conditional on a counter perturbation up to $5.2\times10^{-11}$ per raw mean and $1.02\times10^{-10}$ on the difference, peak indices stay fixed and each fitted angle moves by less than 0.002°. Neither test bounds the systematic shift from the finite pulse.

## Can the reference have created the extra direction?

Without subtraction, a part of the raw signal that reverses sign on reflection around the prompt axis first crosses $10^{-5}$ at appointments 627 and 590. The corresponding ordinary late waves cross at 626 and 590. The transverse moment of the actual signal correlates above 0.999 with the withheld waveforms in both second-arrival windows. A single ordinary image and delayed copies of it are symmetric. No second reading is recovered on them. A second emitter or an asymmetric scatterer could also break this symmetry.

Freeze an [independent angular reader](ODD.md) using reflection about the nearest symmetry axis of the prompt, then change radius and both offsets. This reader receives **only seven local records**, no ordinary templates. It uses two angular moments and the small-aperture plane-wave expansion. At radius 180 the signed splits are **+28.500°** and **−28.310°**. All four ordinary trials return no second direction. Both pass the three-degree check. The finite aperture biases the estimate. [Raw means](odd.npz) · [Decoder](odd.py) · [Outcomes](odd.json)

## Replay

Use the RER research Python environment, a C++17 compiler and the sibling Collider checkout. From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_27/pentagon_light/free_images
mod=model.candidate_laws.reciprocal_seam.openwave.row_27.pentagon_light.free_images
python -B -m "$mod.measure" --verify
python -B -m "$mod.odd" --verify
python -B -m pytest -q "$d"
src="$PWD/$d/Midpoint.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$src")
~~~
