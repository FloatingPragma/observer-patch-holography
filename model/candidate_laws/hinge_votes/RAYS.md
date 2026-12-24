# Can first signals give a shared distance?

[Hinge Votes](README.md) · [Plan and revision](RAYS_PLAN.md) · [Receiver](rays.py) · [Releases](ray_trial.py) · [Bounds](ray_bounds.py) · [Measurements](rays.json) · [Checks](test_rays.py)

**On these prepared disks, interpreting the first disturbances as fastest signals of a smooth stationary geometry fails.** At Level 4 three receivers can each reach the centre within four local intervals in the reciprocal comparison. Their pairwise separations would have to be at least eight. Each pair would therefore lie in opposite directions from the centre. This is impossible for three distinct directions in any Euclidean dimension. With exact arrival positions it also conflicts with unique continuation of shortest paths in a smooth travel metric.

The [single contact](CONTACT.md) left an ambiguity between local delay and travel time. Here the contradiction survives arbitrary fixed clock offsets, fixed receiver lags and nonnegative time spent forwarding the disturbance. A six-direction surface rule predicts all 72 first positions at the finer setting. This test leaves slower signals, a different field observable and the continuum limit open. Hinge Votes is a candidate. The final law remains open.

## 1 · What the controller changed

Use a complete settled sphere at each level, root zero and the [disk preparation](PHASES.md). Run a pilot and a quiet control, then six new openings per preparation. Switch the signs at one triangle on all three sides before repair, preserving opposite signs. Each corner sees zero or two sign changes. The initial votes, the repair decisions and the launch magnitudes agree. The experiment checks the changed contacts and all first magnitudes after release. Each run evolves every home and retained word with the [independent replay and error bound](README.md).

| Pilot seed | Level | Centre O | Outer homes A, B, C | Arm length in contacts | Turn and colour |
| --- | ---: | ---: | --- | ---: | ---: |
| 14130412 | 3 | 63 | 58, 50, 54 | 2 | 1 |
| 14130413 | 4 | 192 | 290, 108, 201 | 4 | 2 |
| 14130414 | 4 | 192 | 201, 290, 108 | 4 | 0 |

An arm is the unique shortest contact path from O to an outer home. Extend it beyond the outer home to place a switch, called positive. Place a second switch in the opposite direction, called negative. These labels specify separate preparations. Each receiver knows its local slot convention and which releases to compare. The controller supplies the layout for predicting responses. The distance test itself takes only the six labelled sets of four readings and the witnessed directions of transmission.

## 2a · What the receivers measured

A receiver learns the [single lane response](CONTACT.md) from its first two groups at unit gain. For each of its three lanes the coefficients $l,A,B$ predict the quiet triple $(7l\mathbf1+Au+BKu)/3$ at every position from 1 through 16. The calibration is exact on the proved grid. Later words are rounded to the declared fractional precision. The execution enclosure must identify the same bin at both ends.

Listen for the first group for which no single position explains all three lanes. Each lane votes for every position whose three words are within half a bin. Require exactly one position in the union of those votes. One unchanged lane suffices when others have no match. A disagreement, absence of votes or absence of an alarm gives no time. The reader uses local order to stop at the first change. It receives no source address, predicted position or quiet run. Quiet controls give no alarm over the observation windows.

For example, the first Level 4 preparation gives the following 32-bit fractional readings.

| Switch | Home | O | A | B | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| +A | 296 | 8 | 4 | 12 | 12 |
| −A | 216 | 8 | 12 | 8 | 8 |
| +B | 120 | 8 | 12 | 4 | 12 |
| −B | 48 | 8 | 8 | 12 | 8 |
| +C | 228 | 8 | 12 | 12 | 4 |
| −C | 404 | 8 | 8 | 8 | 12 |

**The first attempt missed an alarm.** With 16 fractional bits home 201 sees no change from 296 through position 12. The largest change there is about $44709/2^{32}$, less than one coarse bin. The [follow-up](RAYS_PLAN.md) used 32 fractional bits, retained the earlier outcomes and included the rotated preparation. It resolves every first arrival. Rotation preserves the ordering pattern and repeats the coarse miss at home 108 from 228. It tests relabelling and a different opening. These histories overlap and do not give independent samples of a population.

The [receipts](rays.json) include both sets of positions, the altered slots at the finer precision, local progress along each arm and the SHA-256 digests. The field `minimum_bins` is a lower bound, rounded down, on the largest absolute word change at each station in units of $2^{-32}$. It subtracts the errors of both executions.

### How to tell that a change traversed the arm

For +A the change goes from A to O. For −A it goes from O to A. Check both directions on all three arms. At every relay the first altered input comes on a single lane. The next home first sees a change on the contact from that relay. Reconstruct the outgoing triple from the relay's calibration, its earlier quiet responses and the measured incident change. Use the actual strength-dependent reflection. The prediction is made before comparing the recipient words. Three input errors of at most half a bin $\epsilon$ give a prediction error of at most $(5/2)\sqrt3\,\epsilon$ by the [reflection bound](../hinge_ratio/PATCH.md). Allow $6\epsilon$ including receiver rounding. Also reject the unaltered triple at the receiver.

Check causal support separately on the whole screen. Only the switched sides differ at launch. A single exchange reaches at most one neighbour. The shortest contact distance therefore bounds the first possible change from below. Earlier triples agree exactly in the rounded executions. At the predicted first contact the change exceeds the combined execution uncertainty. This excludes earlier indirect traffic through the exterior. It also checks the use of quiet inputs in the prediction.

## 2b · A test without synchronized starts

Consider a stationary description with a reciprocal fastest travel distance $D$. Assume the following.

* Each release starts at a single source, at an arbitrary time. Its first detected front at a home represents earliest arrival up to a fixed receiver delay. Each home has a fixed increasing conversion $f_i$ of its own reading across preparations. Include its origin and receiver delay in that conversion.
* The witnessed chain transmits the disturbance between the named receivers in the proposed geometry. Forwarding may take additional nonnegative time. The preparations keep the same travel geometry and receiver calibration.

Write $T_i(s)=f_i(t_{si})$ for the converted reading at $i$ for switch $s$. Under the first assumption $T_i(s)=b_s+D(s,i)$ for a free start $b_s$. Write $p_i,m_i$ for the positive and negative switches of arm $i$.

The transmitted changes in both directions give the upper bound

$$
D(O,i)\le U_i=\frac{T_O(p_i)-T_i(p_i)+T_i(m_i)-T_O(m_i)}2 .
$$

Here $T_i(p_i)$ means the reading at $i$ for switch $p_i$. For each outer pair the triangle inequality gives

$$
D(i,j)\ge L_{ij}=\frac{T_j(p_i)-T_i(p_i)+T_i(p_j)-T_j(p_j)}2 .
$$

Each difference on one release cancels its unknown start. The opposite differences cancel fixed endpoint offsets. No subtraction of an assumed processing time is needed.

### Two checks on the geometry

**Arbitrary fixed increasing calibrations.** Let $h$ be 2 or 4 in the table of preparations. The two central readings on every arm agree. For outer receiver $i$ its own positive switch gives 4. Its own negative switch and both other positive switches give $4+2h$. Thus

$$
U_i=\tfrac12\big[f_i(4+2h)-f_i(4)\big]>0,\qquad
L_{ij}=U_i+U_j .
$$

The triangle inequality through O now forces $D(O,i)=U_i$ and $D(i,j)=U_i+U_j$. Suppose minimizing paths to O exist and extend uniquely as geodesics through that regular interior point. Fix one such path per receiver. Joining any two through O must minimize length. Both B and C would have to continue the very same incoming path from A. Their paths from O would coincide up to the nearer endpoint, giving a shorter B to C path. This contradiction applies to a smooth static optical metric with those properties. It requires exact equalities. A branching network can realize them.

**Finite errors in a common unit.** For any Euclidean vectors $v_i$ from O to the receivers,

$$
\sum_{i<j}|v_i-v_j|^2=3\sum_i |v_i|^2-\left|\sum_i v_i\right|^2 .
$$

Consequently $\sum L_{ij}^2-3\sum U_i^2>0$ excludes every Euclidean dimension. In the measured position units this difference is $3h^2$. If every time can move by $\eta$, reduce each lower bound by $2\eta$ down to zero and increase each upper bound by $2\eta$. The test still excludes Euclidean distances at $\eta=h/24$. It loses that guarantee at $h/20$. This tolerance applies in the common units. It is separate from the exact argument for arbitrary clocks.

**Missing data.** The original pair test lacks a reading on both Level 4 coarse runs. As a subsequent check, bound each pair by half the spread of *all available* within-release differences, omitting any missing pair. The triangle inequality justifies every such comparison. With the two missing alarms left blank, the Level 4 lower bounds are 6, 8 and 8 against upper bounds of 4. The squared difference is 20 and remains positive at $\eta=1/12$. This test loses the exact three-way saturation. If only the average of the three outer positions is kept in the fine runs, it is the same on every launch, as is the central position. That reduction loses the exclusion.

## What survives

The supplied surface chart predicts the readings without a smooth metric. For the two orientation-zero addresses separated by $(x,y)$, the test uses

$$
H(x,y)=2\max(|x|,|y|,|x+y|).
$$

Two contacts allow any one of the six elementary triangular moves. The maximum gives a lower bound on the number of moves. Taking steps that reduce both opposite signs together and then the remaining coordinates attains the bound. The complete-sphere check tests for shorter exterior routes. This is an explanation using the apparatus chart. The four readers did not infer the chart from scratch.

Directional response is a serious alternative. For example $E=2\sqrt{x^2+xy+y^2}\le H$ in the same chart. A Euclidean signal with an extra delay depending on direction and distance $H-E$ would give these same positions. Such a delay violates the fixed receiver assumption. A weaker leading signal below resolution could also change the identification of the first physical arrival. These tests reject treating the measured fronts themselves as the fastest smooth propagation. They leave the field response inside the front, alternative detectors and scale dependence to be tested.

## Replay

~~~sh
python -m model.candidate_laws.hinge_votes.ray_trial
python -m pytest -q model/candidate_laws/hinge_votes/test_rays.py
~~~

Compare the parsed output with [rays.json](rays.json). The [checks](test_rays.py) use the measured positions without the chart for both distance arguments.
