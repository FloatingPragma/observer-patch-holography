# Mixing flight directions on the same charged release

A single native appointment word sends the released mark to both neighbouring receivers. Copying the mark's intermediate addresses changes the all-plus acceptance rates. The phase-even clock gap stays consistent with zero. A supplied selector for two opposite schedules gives a resolved phase-even shift that reverses with its plate. Recording the first scheduled edge removes that shift. [Design](DESIGN.md) · [Raw observer records](records.json.gz)

The comparison uses both [aligned level-202 releases](../matched_native_flight/README.md), their five- and seven-port circuits, and the held epochs at sweeps 48, 500 and 1,000. The replay authenticates all 24,000 archived center detector bits. It verifies the booked edges and independently ranged lengths against the earlier flight receipts. The count intervals below are simultaneous 99% bounds for seeded draws from the finite detector laws.

## A native booking word shared by both directions

The mark is loaded on the common orbital line of the commissioned release, with identical supplied clear stocks at the other ports. The observer offers each native edge once around the ring and then repeats the edges in reverse order. The complete word retains plus at each offer. The first minus stops the trial and the switch recovers the rung it lent to the sign pointer. A localized preparation gives completed readings at both neighbours. At the five-port range these neighbours register about 5.77% and 2.95% of all staged starts in the coherent arm.

| Range in half-return ticks | All-plus rate, standing | All-plus rate, first winding | Phase-even gap |
| --- | ---: | ---: | ---: |
| 5 | [0.99965, 1] | [0.04102, 0.04181] | [−0.02514, 0.02401] |
| 7 | [0.99965, 1] | [0.14398, 0.14486] | [−0.02017, 0.02019] |

Copying the initial address and each later address makes the standing and winding acceptance laws identical. The acceptance intervals on the five-port circuit lie within [0.09137, 0.09223] for both inputs. The native booking word therefore gives a phase-sensitive propagation measurement on a shared edge record. The phase-even gap is in radians per complete forward-and-reverse word relative to the common orbital clock. The positive plus branch has no additional orbital turn on this shared line.

On the one-mark code with equal clear stocks, the enrolled plus instrument restricts to the real projector ((I+S_e)/2) for the spatial swap (S_e). If (A) is the first half of the schedule, the complete return is (K=A^dagger A). The held winding comparison (langle p|K^r|pangle) is a squared norm at every integer (r). For even (r=2m) it is (|K^m|pangle|^2), and for odd (r=2m+1) it is (|AK^m|pangle|^2). This proves the zero phase on every resolved comparison for this word. The distinct all-plus rates establish that the native filter changes the accepted amplitude. This experiment uses the archive-derived loaded orbital and a separate common clock comparator. [Exact native restrictions and count banks](native_word.py) · [Finite norm identity](DirectionMixing.lean)

## Two opposite schedules with a supplied selector

Each direction uses the same (N-1) selected minus exchanges in opposite orders. Both material directions use the same orbital reference and winding preparation. A supplied local reverse-arm correction aligns the three orbital lines to the common forward frame. Its largest setting is 1.3244 radians. Each booked edge remains present in the direction-recorded arm. The supplied coherent selector withholds the intermediate edge labels and then records bright or dark at the end of the period. The first edge already identifies the direction whenever it is recorded.

| Range in half-return ticks | Winding magnitude | Supplied positive plate | Same angle, first edge copied |
| --- | ---: | ---: | ---: |
| 5 | 1 | [0.59429, 0.59460] | [−0.00018, 0.00019] |
| 5 | 2 | [0.20769, 0.20806] | [−0.00017, 0.00017] |
| 7 | 1 | [0.40131, 0.40709] | [−0.00269, 0.00259] |
| 7 | 2 | [0.61659, 0.62133] | [−0.00308, 0.00309] |

These are phase-even clock gaps in radians per selected translation period, with one and two periods compared. The opposite plate reverses the resolved shift in every cohort. Both definite directions and the balanced coherent selector contain zero. On the same held release, the independent material-only bright/dark reader finds bright fractions ranging from **0.2594 to 0.9906** for the coherent quarter-turn arms, conditional on booking completion. The bright fraction with the direction tag is **0.625** for every winding and either plate. The varying bright rate identifies the role of the selector in the clock comparison.

The finite prediction uses the spatial translation factors (e^{-ip}) and (e^{ip}). For bright selection their amplitudes add to (K(p)=a e^{-ip}+b e^{ip}), where the positive quarter plate gives (a=3/4) and (b=i/4). Both completed clock quadratures compare this amplitude with the standing reference. After the standing phase is removed, the opposite-winding product for one period is

[
rac{K(p)K(-p)}{K(0)^2}
=1-left(rac{18}{25}+irac{24}{25}ight)sin^2 p.
]

An orthogonal edge record removes both cross terms in the clock interference. The remaining weighted phase is proportional to (|a|^2e^{-ip}+|b|^2e^{ip}). Its opposite-winding product is real and nonnegative. The copied-edge result follows for either plate and for any finite number of prepared bright periods with the same relative reference. [Finite product and copied-record identities](DirectionMixing.lean)

Both clock quadratures keep the original release sign word, line, aperture refusals, failed bookings and dark selector outcomes before the accepted record. The switch lends one rung per minus and recovers it after copying the sign. Its calibration spans [0.28504, 0.28622] radians per comparison period across both stations. It accounts for this sign controller. The selector, the orbital-alignment actuator and the coherent readout still have their own work. The remaining premise is a fixed native booking circuit with a resolved phase-even clock response and an independent work receiver on the same charged arrivals.

## Reproduction

The retained archive excerpt and the matched-flight receipts suffice for replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.direction_mixing.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_02/direction_mixing
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/direction_mixing/DirectionMixing.lean)
~~~
