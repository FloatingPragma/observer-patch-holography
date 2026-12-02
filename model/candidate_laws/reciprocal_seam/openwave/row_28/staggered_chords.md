# Can relays or oblique chords measure a Level 202 echo shell?

The central observer with key offset 1597151118 received replies at eight successive echo depths. This experiment checks two ways those shared contacts could supply the proper area required for an observer-horizon measurement.

## Staggered circumference

For each echo depth from 1 to 8, retain every enrolled station assigned a depth from one layer inside the selected depth through one layer outside it by its first contribution to the central journal. Count the edges, vertices and components of the induced native contact graph. Its cycle rank is edges minus vertices plus components. All eight ranks are zero. Every closed walk confined to one of these annuli must reverse at least one link. In the nearest shell, the three pairs of reflectors all use the same central relay. Drawing one edge per pair would count the same relay three times.

Widening the band to two layers on either side gives ranks **2, 3, 1, 0, 1, 6, 10, 12**. The full 344-station graph has 424 links and rank 81. The data therefore have genuine circuits. Attaching a measured length on one of those wider circuits to the proper circumference of a single observer shell would require additional evidence about the path.

## Oblique chord

Two named reflectors at offsets 1597151106 and 1597151113 arrive at central ports 10 and 1. The enrolled incidence of the twelve ports gives a rank-three slow response. Its normalized correlation for this pair is −1/√5, hence a hardware angle of **116.565°**. The central receiver recorded the ingress slots. Its twelve primary-write bits were zero, and its directional material detector was unbooked. These native readings supply no calibrated angle between the two reflectors in the observer's reconstructed sky.

An added coherent range instrument gives simultaneous 99% upper limits of **2.008** and **1.922** guide seams on the two radial routes and a lower limit of **3.774** on the shorter detour between reflectors. If all three lengths are direct flat distances, the cosine rule requires an angle of at least **147.68°**. Identifying the hardware angle with the sky angle gives a chord at most **3.343**. Taking a regular planar angle of 120° gives at most **3.404**. Both predictions miss the observed lower limit. The confidence statement uses the added instrument's count model.

The centered static de Sitter alternative also gives a test. Assume both reflectors lie on one round static shell, their two radial readings give its common prompt optical distance *a*, their intervening reading measures a direct optical geodesic, and the tagged crests measure the proper static lapse *q* at the beacon. In that metric q = sech(a/R) and d = 2R asinh[sinh(a/R) sin(θ/2)]. The measured crest interval includes unity. Its lower endpoint still gives a/R ≤ 0.042371. With the registered hardware angle, this bounds *d* by **3.271** guide seams, even allowing any horizon radius *R*. The observed lower limit instead demands an effective sky angle of at least **158.08°**. Joint coverage is at least 98% under the clock and guide sampling models. This tests the combined geometric identifications. The detector data alone select neither a proper sky angle nor a horizon area.

## Finite symmetry check

Even exact icosahedral symmetry and complete Euclidean chord data between twelve measured points can admit different smooth surface interpolations. Keep all twelve points on a unit sphere fixed. Raise the radius to two over an angular cap of 0.1 radians about each of the twenty face centers, smoothly tapering it back to one by 0.2 radians. The caps neither meet one another nor touch a measured point. All 66 straight chords in the ambient metric are preserved, while the area increases by at least 30(1 − cos 0.1), or **14.98%**. This control concerns surface interpolation from finite samples only. A geodesic sphere of fixed radius in a known Euclidean metric already has a specified area.

## Reproduction

In the research checkout, run `python3 -S -B staggered_chords.py --verify` from this directory. In the standalone archive, run `python3 -S -B staggered_chords.py --carrier cell-seams.py --rank rank-attachment.json --verify`. Both commands use the Python standard library. Drop `--verify` to print the result. The experiment reads the enrolled contact extract, the earlier guide's joint intervals, the central rank survey and the two beacon readouts. The companion transverse-guide replay reproduces the guide intervals from the integer detector counts. [Measured ranges](transverse_guide.md) · [Result](staggered-chords.json)
