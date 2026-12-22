# Held recoil on a single native booking schedule

The native schedule gives opposite-winding clock readings with a resolved even phase on a prepared circular line. The same completed runs also change the launched winding, and the phase per period changes when the schedule is repeated. These records exclude treating that return as a free recoil-energy line at the launched winding. [Acquisition and count reduction](measure.py) · [Complete simulated observer records](records.json)

## The comparison

Use the archived localized mark at core row **6,396,870**, port **8**. Enroll the lexically first closed five- and seven-port circuits leaving an off-circuit witness adjacent to port 8. These are 8–1–0–5–9 and 8–1–0–5–4–2–3, with witnesses 3 and 6. Compare standing, both signs of the first winding and both signs of the second winding. All modes follow the same appointment list. The archive provides the source and geometry. The coherent winding launches, identical clear ring stocks and terminal Fourier and clock analyzers are prepared.

Take the forward circuit's native plus branches, apply a retained one-negative turn on the off-circuit seam at port 8, and apply the same circuit plus branches in reverse order. The witness is orthogonal to both the common clear axial ray and the marked sector. Reading the witness in its turned ray removes the swapped amplitude and keeps one half of the local turn amplitude on each placement. Each observer records every first refusal, the witness failure and both terminal clock signs. Independent native clock draws calibrate the orbital splitting on the witness seam. Separate terminal winding draws resolve the whole returned winding distribution. Runs compare one and two complete periods, with fresh witness stocks.

Let $A$ be the forward chain of native plus projections and $D$ the one local rotation selected by the witness. The accepted material return is $A^{\mathsf T}DA/2$. The sign average of the two opposite-winding phases removes the term odd in winding. A term even in winding can come from how much of each input reaches the one active port. The round with the turn parked keeps every booking and sign rule and removes this phase.

## What the observers read

The intervals enclose both simulated stations at simultaneous 99% conditional counting coverage. Phases are radians per period relative to the standing read. The last column uses accepted runs with the same launched first winding.

| Circuit | First-winding phase after one period | Phase per period after two | Fraction with changed winding after one period |
| --- | ---: | ---: | ---: |
| Five ports | [0.015178, 0.015189] | [0.019073, 0.019112] | [0.210917, 0.210922] |
| Seven ports | [0.007995, 0.008002] | [0.010191, 0.010203] | [0.084928, 0.084931] |

The second winding doubles the first wave number. On the five-port circuit the positive gap ratio is at most **1.603** at one period and at most **1.308** at two. A single positive Lorentz mass with twice the physical momentum would give a ratio strictly between **2 and 4** at either hold. The seven-port ratios pass that necessary bound while the winding leakage and changing phase rate independently fail the free-line test. The opposite circular orbital reverses the phase. The archived raw orbital and the parked-turn control give even phases consistent with zero. [Kernel-checked doubled-momentum bounds](HeldRecoil.lean)

The fixed native schedule measures a conditional return on the marked material. The records establish a turn-dependent phase and a winding change. Attaching a recoil energy requires a preserved material momentum, a stable moving-minus-rest clock line and an independent work comparison on that same release.

## Held optical control

The existing refined optical counts have a common standing clock and independently resolved first and second momenta in a 1:2 ratio. Give their material clock its most permissive single-scale comparison and use the first moving line to eliminate the momentum conversion. One Lorentz mass then requires $E_2^2=4E_1^2-3E_0^2$. The independent second reading misses on both archived optical releases, even after refinement. The refined squared residual is at least **0.0005898 radians squared per period squared** with the original counting intervals propagated. This tests the two-winding clock relation on that prepared fixture. [Optical records and independent decoder](../cyclic_recoil_refinement/README.md) · [Finite identity](HeldRecoil.lean)

With a physical rest-energy anchor of 511 keV, the held gains at $pc=511$ keV and $pc=1{,}022$ keV would be **211.663** and **631.631 keV**. Neither condition is yet established on a native free band. **OW-02 remains Partial.**

## Replay

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.held_native_recoil.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/held_native_recoil/HeldRecoil.lean)
~~~
