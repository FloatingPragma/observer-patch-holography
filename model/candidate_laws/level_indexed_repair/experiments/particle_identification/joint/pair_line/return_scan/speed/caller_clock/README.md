# The detector's report returns to the observer who launched the race

On the previous [direct and reflected optical races](../README.md), J (32676876) launched into the same 12-contact guide, and R (32670726) saw the science and reference arrivals on different inlets. **J now receives R's report on its first receipt after the science launch.** R's first disposal alone fails to reach J. Two subsequent grants issued at R suffice on both races when the full response path is included. Each grant clears under ordinary repair. The acknowledgements are an added instrument after detection.

### Which readings close the clock?

The science launch, arrival and closing receipt occur in the same preparation. Every original racing and optical word through R's last original receipt is reproduced. A fresh detector mark is applied on a diagnostic copy only after both expected inlets pay. J receives that mark. The unmarked copy reproduces all outgoing and incoming ports. With one input missing a later return can still reach J, but it lacks the two-inlet report. A diverted return with an extra reference grant can even pay the science inlet. J's shot and R's two original records are required to identify the experiment.

| Short-reference race | Outward launch at J | At detector R | Reply after R's 4th receipt | Later on the same reply |
|---|---|---|---|---|
| Direct | Science issue, before J's first receipt | Reference arrives at R1, science at R2 | J1, via the optical contact X | J2, J3, then R5 |
| Reflected | After X pays back to J1 | Reference arrives at R1, science at R2 | J2, from home 32676879 | Clears before a third J receipt |

Both panels have a report that encloses the science transit. Only the reflected launch has a prior positive J receipt. On that shot J1 precedes R1, and R4 precedes J2. On the direct shot R4, J1, J2, J3 and R5 occur sequentially on one paid trajectory. Three successive R intervals therefore fit in one J interval on the reflected shot, while two J intervals fit inside one R interval on the direct shot. **The ratio of the mean J period to the mean R period in a common dating differs by a factor of at least six** on these cuts. This does not assume an external clock, equal one-way times or direct signal propagation. A stationary calibration assigning one fixed positive duration per receipt at each site across both trials fails. [Paid reader](read.py) · [Checked clock and range inequalities](ClockTransfer.lean)

### A bracket for the actual science transit

In a flat reconstruction with the two laboratories at rest, put $\rho=r(J,R)/c$. Let $H$ be the proper duration on J from its science issue to its first postlaunch reply. On each short-reference race let $L$ be R's elapsed duration from R1 to R2, and $P$ from R2 to R4. If signals travel at most at $c$, the science transit time $T$ in that laboratory satisfies

$$\rho+L\ \le T \le H-P-\rho.$$

The reference arrival at R1 is downstream of the common launch. The reply received by J comes after R4 on the same trajectory. Waiting and detours preserve the two bounds. The reflected history also gives $2\rho + (\tau_{R4}-\tau_{R1}) \le \tau_{J2}-\tau_{J1}$. The direct history gives the independent bound $2\rho+(\tau_{J3}-\tau_{J1})\le\tau_{R5}-\tau_{R4}$.

Consequently the reflected/direct transit ratio is at most $(H_{\rm reflected}-P_{\rm reflected}-\rho)/(L_{\rm direct}+\rho)$ when the local durations and common range are independently calibrated in consistent units. Even the conservative choice $\rho=0$ yields a finite upper bound on that calibration if $L_{\rm direct}>0$. These are bounds on the measured guides, including their holding times. The [elastic mass inference](../README.md#infer-two-masses-from-one-kind-of-scattering) also needs the free-flight part of those times, an independent returned energy fraction, identification of the carrier and a free target. The sixfold clock comparison excludes transferring a single constant receipt-rate ratio to perform that inference.

### Why did the narrower apparatus say five grants?

On each of the original widths 8 and 9, the direct reply reached J after two receiver grants and the reflected reply after five. The extra traffic had left the original measured region at a working home. At width 8 that home is 32670828 and at width 9 it is 32670763. The original outward race agrees on all these copies.

Widen to 12 and 18 on the same Level 202 optical preparation. Every tested continuation then has identical two-ended payments across both widths, and its only loss is to the physical collector 33358365. The qualified reflected reply reaches J on the **second** R grant on both wide openings. On grant two, the 30th contact gives J its marked receipt. The direct arm reaches J on the sixth contact of grant two. Counting grants alone misses the difference. Both reports pass the paid causal and local-clock checks above. [Initial comparison](PLAN.md) · [Boundary control](COLLARS.md)

As a separate control, turn only the initially idle door at X on the direct preparation. The original optical capture and racing words through detection all match. A paid job on a separate copy reads X's next neighbour. **One turn reproduces the reflected arm's entire reporting path**, including every fresh paid word through final clearance, on both tested widths (8 and 12) and all three reference lengths. Two turns sends X's next job to 32676866 and the response reaches J after six or five grants, respectively. This removes the reporting-path distinction by matching one known aspect of the preparation. It provides a control for interpreting a later time difference. The clocks' absolute rates and the duration of a contact remain to be measured. [Idle-door control](X_DOOR.md)

Run `python3 -ISB read.py` for the independent reader. The candidate environment replays `python3 -IB acquire.py WIDTH` at widths 8, 9, 12 and 18 and `python3 -IB door.py WIDTH` at 8 and 12. The original collars cover 36 preparations each. The wider panels cover all twelve one-sense, one-priority cases. The idle-door experiment adds twelve shots per width with a separate work challenge. From RER's Lean project, run `lake env lean /path/to/ClockTransfer.lean`.
