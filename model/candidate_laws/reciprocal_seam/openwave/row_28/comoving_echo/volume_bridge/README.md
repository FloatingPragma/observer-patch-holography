# Does a growing consensus history predict a growing distance?

Across seven challenges to **the same beacon**, the two observers can agree on more and more source reports. Does the distance between them grow? Under the expanding vacuum interpretation of the clock readings, the data exclude a particular decoder in which each distinct shared origin represents a fixed amount of the same shape-preserving comoving spatial region. The records leave room for small positive expansion and for a stationary interpretation. This test uses no future horizon. [Paired journal and clock records](readings.json) · [Finite spatial-volume implication](VolumeBridge.lean)

## One pair, two independent readings

At each launch, observer 0 has a catalogue of distinct origin addresses with their reported sharp loads. Each origin that the chosen beacon directly supplied is already known to both. Every shared origin must be in observer 0’s catalogue. These give lower and upper bounds on the intersection of the two records. To identify the epochs without synchronizing the two observers, pair each launch with the beacon snapshot observer 0 consulted at that launch. Labels 9 and 61 index the first and last launch records. The clock intervals come from separately measured hand quadratures. A report of an already known origin contributes zero to the count. The count is of distinct reported *facts*. Converting them to independent information in bits would require a source and decoding model. [Release, both reporter identities, all seven clock intervals and hashes](readings.json) · [Original clock experiment](../README.md)

| Run | Common origins at first launch, at most | At seventh launch, at least | Minimum length ratio if count measures spatial volume at fixed density and shape | Maximum scale ratio from the seven clocked returns |
| --- | ---: | ---: | ---: | ---: |
| Level 13, complete sphere | 97 | 2,181 | 2.8224 | 1.011705 |
| Level 202, radius 3,000 | 110 | 3,255 | 3.0930 | 1.011943 |

The last column uses the independently acquired double-hand phase panel. The simultaneous 99% upper limits assume the same freely comoving reflector, prompt radial light flight, stable conversion from hand phase to proper time and an expanding flat vacuum geometry with constant rate. All seven challenges were actually carried on productive services using an added passive hand. A static interpretation is compatible. If the geometry and shape are qualified, the raw number of common reports per unit volume would need to rise by a factor of at least **28.55** on Level 202 (21.71 on Level 13). A changing density of historical reports is a direct possibility when observers acquire access to their past. [Native origins and conservative count bounds](measure.py) · [Clock assumptions and regional expansion bound](../README.md)

An independent reconstruction computes the **whole intersection** at those exact events. On Level 13 the common catalogue grows from **82 to 4,295** origins. On Level 202 it grows from **89 to 5,119**. Every origin in the beacon snapshot is already in the central receiver’s catalogue at that launch. The resulting fixed-density spatial predictions are scale factors of **3.7415** and **3.8601** respectively. Using the clock bounds, a preserved cell shape would require the report density to grow at least **50.58-fold** and **55.50-fold**. Pairing the launch with the beacon’s later acceptance is a different causal comparison. It also gives large count growth. [Exact intersections at every launch and acceptance](overlap.json) · [Independent material replay and relation to native deposit](overlap.md)

## The finite implication for a decoded spatial volume

Name the same freely tracked observers at both epochs. Use their clocks and light comparisons to select the spatial sections of the **same comoving region**. Let its proper volume be $V$, its independently decoded amount of information be $I$, and its spatial information density be $\rho$. If the region preserves its independently established shape, the chosen separation $D$ has one shape factor $q=V/D^3$ at both epochs. The measured premises $I=\rho V$ and common $q$ give

$$
\left(\frac{D_2}{D_1}\right)^3
=\frac{I_2}{I_1}\frac{\rho_1}{\rho_2}.
$$

An increasing spatial volume alone leaves the separation of a particular pair undetermined. For example a rectangular cell with side lengths $(1,1,1)$ and later $(1,2,2)$ quadruples its volume while its first edge keeps the same length. A decoder may supply the shape and density structurally. If calibrating them by range, use a separate survey and reserve the target echoes for prediction. Counting all events in a longer common past measures a different region each time. Even a fixed spatial cell can support a growing causal history. The OPH screen-area capacity relation requires its own identification and calibration before it can be applied to a comoving volume. [Shared finite causal intervals](../../volume_readout/small_sphere_diamonds/README.md) · [Screen identification](../../simpler_route/CRITERION.md)

Increasing separation and accelerating separation make different three-epoch predictions. Under constant shape and density, write $I=kD^3$ with $k>0$. At equally separated readings of proper time, the second distance increment exceeds the first if and only if $I_3 > k(2D_2-D_1)^3$. In particular, equal positive increments of $I$ then give strictly **smaller** increments of $D$. Consequently a constant increment of information per proper tick on this decoder predicts expansion with deceleration. The principle of adding records alone supplies neither the sign of the spatial distance change nor that of its acceleration. [Lean proof of the ratio, acceleration threshold and equal-increment result](VolumeBridge.lean)

A positive test would specify the spatial information that can be decoded at each epoch, with an independently justified density and shape law, then predict the third range of an identified free target. The comparison must distinguish source drift, reply latency and a freely receding target moving at constant velocity. An independently released and a held target can return different answers on the same background. A stationary pair on the native instrument can acknowledge four independent marks at constant measured range. [Exact free and held controls](../consensus_range.md) · [Stationary pair with a continuous native field](../../../row_26/mass_gravity/stress/strain/shared_range.md)

From the repository root, with the mounted release, replay the joined measurement. The saved receipt includes the SHA-256 of each run manifest, the clock record and the bounded central journal input encoded in origin order.

~~~sh
python -m model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.volume_bridge.measure
cd Lean
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/volume_bridge/VolumeBridge.lean
~~~
