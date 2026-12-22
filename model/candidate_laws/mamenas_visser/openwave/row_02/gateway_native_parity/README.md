# Native exit bookings select parity and erase the signed spatial reading

Both simulated stations resolved opposite signed translation readings before booking the exit seam. A single sharp retained booking puts the released charge in the recorded exchange parity. The signed chart reading vanishes on either parity, a second booking repeats the first sign, and the local clock-rung frequencies agree when the signs are pooled. An unsharp control preserves a measured signed reading. [Design](DESIGN.md) · [Detector counts](records.json.gz) · [Finite signed-response identity](NativeParity.lean)

The comparison uses the same 240 held level 12 and 13 donors from My Passport as the previous [gateway comparison](../gateway_reciprocal_impulse/README.md). It keeps 197 eligible exits, 39 gateway refusals and four exit refusals, both launch phases and every earlier history. Both internal orbitals of the actual released pair enter the retained booking. The archive identifies the pair of adjacent ports. Separate keyed radar controls on the assigned link return after two scheduled ticks in either direction. Cutting the link yields only erasures. The radar schedule, phase pulse and five-bin terminal chart are supplied apparatus.

| Observer comparison | Result |
| --- | --- |
| Hold the kicked charge without booking the exit | The signed sine mean resolves both directions. Its magnitude is above 0.44475 at simultaneous 99% confidence across the cohorts. |
| Book the sharp retained comparison | Either nonzero kick reduces the positive sign rate by over 32.20 percentage points. The two kick directions give the same sign law. The signed sine mean is consistent with zero after conditioning on either sign. The largest upper bound on its magnitude is 0.104 across the sharp, repeated and copied cohorts. |
| Repeat the same native booking | Every repeated sign agrees with the first. The signed mean is consistent with zero on both repeated sign words. |
| Copy the exit address before booking | The initial phase contrast disappears. The native sign rate agrees with one half. |
| Use a calibrated unsharp pointer | The held sine mean and the measured pointer visibility predict the surviving sine mean on separate counts. The surviving mean has magnitude above 0.35461 at simultaneous 99% confidence. |
| Record the marked rung jointly | Pooling signs over arrivals bounds changes in each local clock-rung frequency below 0.00575 across kick and booking settings. |

There are 11,820 banks of $2^{26}$ original simulated starts. Each keeps the gateway history, booked signs, signed Fourier bin and local marked rung. The clock projectors use the separately calibrated [exit-seam rungs](../gateway_exit_fringe/README.md). The replay verifies the exact per-history predictions before drawing counts. The count intervals pool histories and condition on arrival or the displayed sign word. The archive uses flattened detector indices paired with nonzero counts. Its axis order is gateway history, native sign history, chart bin and marked rung, with lengths from the history, sign labels, five bins and three rungs respectively. A missing index has count zero.

For a retained sign $s$, the sharp comparison is $(I+sS)/2$ followed by identical local turns at both endpoints, where $S$ exchanges the two full registers. The two turns commute with exchange. In the common marked-first chart the two placement blocks are therefore related by the real multiplier $s$. At each rung the terminal profile is proportional to $1+s\cos(2\pi k/5)$, so the signed sine component vanishes and the next sharp booking excludes $-s$. The turns preserve the measured rung projectors, so pooling the two signs removes the interference term from the rung probabilities. For a pointer with visibility $\eta=0.6$, the finite detector identity gives a pooled signed response of $\sqrt{1-\eta^2}=0.8$ times the held response. The separate pointer standards and the unsharp count bank test that implication. [Sharp branch sum](../charged_recoil/ChargedRecoil.lean) · [Signed detector factor](NativeParity.lean)

The counts establish the parity restriction on the actual archived release under this booked native continuation. The supplied [optical free guide](../gateway_optical/README.md) has its own recoil and clock measurement. Establishing a native free band that transports the signed phase and supports both measurements remains open.

Read-only replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_native_parity.measure
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_02/gateway_native_parity/NativeParity.lean)
~~~
