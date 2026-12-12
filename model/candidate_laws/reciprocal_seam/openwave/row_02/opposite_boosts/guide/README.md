# Do two guide settings compose like boosts?

**A repeated boost would more than quadruple the paired energy change. The two charged guides give a factor of three.** This tests an interpretation of the [existing sector readings](../../charged-stock-guide.json). The same comparison could determine an energy above an unknown detector zero if the boost law held.

## The comparison

The receiving station compares the work readings $W_j$ on copies prepared in translation sector $j$. Write $D(j)=W_j+W_{-j}-2W_0$. Suppose the readings give the total energy of one identified excitation in common units, with a common additive zero. Let settings $\pm a$ represent opposite Lorentz boosts with factor $A$ and settings $\pm b$ a second pair with factor $B$. The hypothesis under test identifies the four sectors $\pm a\pm b$ with the outputs of those two successive settings in that order.

For initial positive energy $E$ each signed pair averages to the incoming energy times the boost factor. The momentum terms cancel. Apply this first to the second boost at each first output, then average over the first signs. The mean final energy is $AB E$, even for different axes. Therefore $D(a)=2E(A-1)$ and

$$
 Q=D(a+b)+D(a-b)-2D(a)-2D(b),\qquad
 E Q=D(a)D(b).
$$

For two nonzero boosts $Q>0$ and the equation determines $E$. A repeat gives $D(2a)/D(a)=4+D(a)/E>4$. No numerical rapidity, momentum or signal speed enters. The [finite proof](Composition.lean) allows arbitrary momentum terms odd in each sign. A [control](test_measure.py) with initial energy 5, transverse motion and two orthogonal boosts recovers 5 with detector zeros 0 and 19. Repeating the first boost gives a ratio of 4.5.

## The guide check

At Level 13 the [booked guides](../../COMPACT_LEPTON_TAG.md) use distinct heralded negative singles. The archive supplies births and contacts. Each sector was projected separately on simulated copies. **No sequential boost or free motion was recorded.** The comparison asks whether these readings can represent the proposed compositions. The unequal settings test a second assignment of the sector labels on each guide. They do not join the two births.

For $L$ ports take $a=L/6$. The guide gives $D(j)=2(1-\cos(2\pi j/L))$ in exchange units. The cosine addition identity gives $Q=-D(a)D(b)$, opposite in sign for every two nontrivial sectors. For a repeat, $D(a)=1$ and $D(2a)=3$.

| Receiver | Ports | Repeat ratio | Repeat Q | Other step b | Unequal Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1014049 | 18 | 2.932–3.064 | −1.087 to −0.926 | 2 | −0.546 to −0.398 |
| 1014051 | 30 | 2.917–3.055 | −1.104 to −0.936 | 4 | −0.751 to −0.590 |

The [decoder](measure.py) pools 131,072 simulated binary trials per edge in each uniform sector. It recomputes two-sided exact binomial intervals with tail probability $0.01/(4L)$, giving simultaneous coverage of at least 99% over both guides. The common sharp-load cost of 16 cancels. Bounds retain the uncertainty of the central exchange count and round outward.

This excludes these assignments with a common energy calibration. Changing the stock price or fitting a different rapidity for each of the two individual settings cannot repair the joint comparison. A different identification of the joint outputs, losses to the guide or a different detector would need a separate test. Even a positive inversion would require an independent [rest check](../README.md) and particle identification before weighing an electron. This Level 13 result makes no transfer to Level 202.

## Replay

Release `20261203-electric-seams-v1` [manifest](../../../../runs/manifest.json) SHA-256 `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The [Level 13 material comparison](../../../../../reciprocal_seam_history/coupled_v2/level13-material-identity.json) identifies the archived manifest `bf4b660be12f455ac1774f7a977636dbcfdab7c16791db9be11e1398a2606ec0`. From the repository root run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_02/opposite_boosts/guide
python3 -B "$d/measure.py"
python3 -B -m pytest -q -W error -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Composition.lean")
~~~
