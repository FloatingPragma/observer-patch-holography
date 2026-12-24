# Can a clock read a pulse that disturbs it?

[Plan](PATCH_PLAN.md) · [Preparation](patch.py) · [Reader](patch_read.py) · [Path prediction](front.py) · [Complete releases](patch_trial.py) · [All approaches](approach.py) · [Tests](test_patch.py)

**A prepared home can read a pulse and its arrival together.** On two of six approaches a single home needs a known detector gain or a comparison with neighbours. Both Hinge Ratio and Hinge Pairs show this limit. Their transmitted amplitudes differ. The final law remains open.

## 1 · Make a local clock after the global condition fails

The [steady sector](PHASE.md) is empty for an unedited whole sphere on Levels 1 and 2. On a regular disk, write $M=I+X+Y$ using the [two signed shifts](../hinge/packet_clock/FIELD.md). The first incoming signs have blocks $-M,M^T$. The [planned periodic pattern](PATCH_PLAN.md) gives signs $u,v$ on the two halves with $M^T u=v$ and $Mv=u$. Both identities hold on all 64 residues of the eight by eight period. Changing frame by these signs therefore puts the constant launch in the required band.

Each pilot’s first incoming signs fix the starting frame. The controller aligns the disk, sets the pattern, leaves the exterior frame alone and runs the full repair again. No edit is needed in this preparation. Inside the disk the launch and all contact signs agree with the periodic solution. By locality, a reading at the centre through delivery $R$ only uses paths within the disk of radius $R$. The clock prediction through that delivery is exact even when the exterior changes. In particular a home on the Level 2 sphere can read a phase despite the failure of the global condition.

## 2a · Distinguish a changed lane from a changed phase

Use groups one and two of the **same switched release** to calibrate one corner. Each witness also calibrates from its own deliveries. An earlier reader used the ordinary run for these two groups. That needlessly required a matching preparation. The single-release correction gives the same decisions. The controller switches one home with a unique shortest path to the receiver. Only the lane on that path can change at the first possible arrival. Test all positions from three through the given window. For each, drop each of the three lanes in turn. Keep a pair of position and dropped lane if one positive gain maps both remaining predicted words into their measured intervals. The reader gets the triple, its error, the calibration and the window. It gets no chart, address of the source, path length or switch label.

Here are the first three comparisons and the two reserved changes of chart. The clock reads the stated arrival and lane uniquely on each law. The pulse is the signed change of the affected word in calibrated packet units. The last two columns give the detector precisions defined below.

| Receiver | Switch | Window ends | Arrival | Lane | Ratio pulse | Pairs pulse | Ratio bits | Pairs bits |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | 17 | 5 | 5 | 2 | 0.0108424 | 0.1024 | 9 | 4 |
| 63 | 105 | 10 | 10 | 2 | $9.72\,10^{-8}$ | 0.001048576 | 24 | 11 |
| 192 | 272 | 16 | 16 | 2 | $-2.90\,10^{-12}$ | $-4.29\,10^{-6}$ | 38 | 19 |
| 63 | 334 | 10 | 7 | 2 | 0.000980274 | 0.016384 | 11 | 7 |
| 63 | 366 | 10 | 9 | 0 | $-3.50\,10^{-7}$ | -0.00262144 | 22 | 9 |

The three intervals at arrival are pairwise disjoint. A pure clock triple always has two equal lanes, even with an arbitrary continuous phase in either parity and a free overall gain. Retiming that clock alone cannot produce these readings. The placements deliberately put the signal on one of the repeated lanes. Removing that restriction matters.

**Detector limit.** Give the final triple a gain of $7/5$ hidden from the reader. Round each word to a multiple of $2^{-b}$ and give the reader a half-bin uncertainty. All rounded words here are unambiguous in the execution enclosures. The reported $b$ is the smallest precision for which the position and lane are unique and the three intervals disjoint at this and every tested finer setting through 56 fractional bits. The initial calibration is separate. This does not establish an optimum detector or target an empirical detector resolution.

[Ratio reports](patch.json) and [Pairs reports](../hinge_pairs/patch.json) give the paths, seeds, clock decisions, signed changes, uncertainties, pilot and execution digests. Both use root zero. The first three preparations are on Levels 2, 3 and 4. The last two are on Level 3. Pairs uses its exact integer execution with the [usual normalization](PROBE.md).

## 2b · All six approaches, including the two that fail locally

On Level 3, seed 14130333, home 63 has a prepared disk of radius ten. Switch each source separately. Give the readers positions three through nine as alternatives. All six changes first reach home 63 at delivery six. Here are the compatible positions on **each** law.

| Switched homes | Changed lane | Local, free gain | Local, known gain | Neighbour majority |
| --- | ---: | --- | ---: | ---: |
| 153, 358 | 0 | 6 | 6 | 6 |
| 73, 134 | 1 | 3, 5, 6, 7, 8, 9 | 6 | 6 |
| 102, 329 | 2 | 6 | 6 | 6 |

When the sole unequal lane changes, dropping it leaves two equal words. Several positions then fit by changing gain. All admissible positions identify the same lane. Homes 61, 62 and 60 each compare a whole triple against their own first two deliveries with individual positive gains hidden. Their comparisons refer to the same group by supplied event matching. The two neighbours off the unique path are still undisturbed. They each identify position six. The neighbour on the path finds no match on [Ratio](approach.json) and also reads six on [Pairs](../hinge_pairs/approach.json). No vote from that neighbour is needed. This is a finite comparison of reports with a shared preparation.

## Can one predict the amplitude before changing the source?

The controller making this forecast uses the announced path and the first two ordinary reports along it. This is a separate calculation on the law. This is more information than the local timing test receives. The first changed input is minus twice its original value. At the first affected delivery at each intermediate home, call the change $\delta$, the ordinary input on that lane $x$, the three-lane sum $U$ and the ordinary five-lane mean $m$. The three slots coincide in the unedited sector, so the change in the local square is $3\delta(2x+\delta)$. The stored words have not changed yet. From the [clock formula](PHASE.md#the-exact-phase), their sum at one corner is $5m-U$. Along the next contact of incoming sign $b$, the change is

$$
\delta'=b\left(\frac{2[U+\delta+s(5m-U)]}{3+2s^2}-2m\right),\qquad
s=1+\frac{\delta(2x+\delta)}{20}.
$$

On Pairs set $s=1$. The magnitude after $d$ contacts is then $4(2/5)^{d-1}$. On Ratio evaluate the recurrence with 128 fractional bits and propagate the error below. The path prediction agrees with the full execution enclosures on all eleven switches per law. The first three comparisons motivated the formula. The two further settings and the six approaches were reserved before their runs. The path calculation needs no internal register from the simulator.

## How accurate is the Ratio execution?

The [enclosure](enclosure.py) is limited to unedited openings. It checks settlement and executes every lane of every home. The fixed grid is a numerical approximation to the rational law. It is not a finite-alphabet replacement law.

Write $F(X)=R_s X$ for the reflection at a home on the three corner rows together. The unit line in each row makes angle $\alpha=\arctan z$ with the external uniform direction, where $z=s\sqrt{2/3}$ and $s=\|X\|^2/60$. Varying the direction of $X$ at fixed norm therefore preserves lengths. For a unit radial variation the additional term from varying the line has length bounded by

$$
2\|X\|\,|d\alpha/d\|X\||=\frac{4z}{1+z^2}\le 2 .
$$

Indeed the derivative of the reflection with respect to the angle has operator norm two on the changing plane and vanishes on its complement. The additional term is perpendicular to $R_s X$ by constancy of the reflected norm at fixed input. Undo the orthogonal factor. The differential is a shear from the radial to a perpendicular direction of size at most two. Its largest singular value is at most $1+\sqrt2<5/2$. At zero the derivative is the fixed reflection. Integration on line segments gives the global bound. Independent homes and signed routing preserve that bound for the full step.

Round each outgoing word to the nearest multiple of $2^{-96}$ before transport, with ties toward positive infinity. Starting at $e_0=0$ on $N$ homes, use

$$
e_{t+1}=\tfrac52e_t+\lceil\sqrt{15N}\rceil\,2^{-97}.
$$

This bounds the Euclidean error and therefore every received coordinate. The single-path predictor varies one word identically in all three slots. Its input and output norms both carry the same factor $\sqrt3$. Use the same multiplier with rounding term $2^{-129}$ for this scalar recurrence. The largest Level 4 word error through sixteen groups is below $2.73\times10^{-21}$.

The independent replay uses equal slots, rational scalar updates and a separate gather from neighbouring reports. Every rounded word must agree. On Level 2 the direct exact Ratio kernel also checks every delivered word against its enclosure. The grid digest reads all fifteen integers per home in group, home, corner and lane order, in signed lowercase hexadecimal, separated by commas with one newline per group. The pilot and exact traces retain their own [digest conventions](README.md#independent-execution).

**Limits.** The law and controller supply the preparation and grouping. The changed lane measures a direction at that receiver on a surface. The pulse is an intervention before settlement. No independent physical duration, distance, third spatial direction, gravitational time shift, stable particle or mass follows.

~~~sh
python -B -m model.candidate_laws.hinge_ratio.patch_trial
python -B -m model.candidate_laws.hinge_ratio.patch_trial --control
python -B -m model.candidate_laws.hinge_ratio.approach
python -B -m model.candidate_laws.hinge_ratio.approach --control
python -B -m pytest -q model/candidate_laws/hinge_ratio/test_patch.py
~~~
