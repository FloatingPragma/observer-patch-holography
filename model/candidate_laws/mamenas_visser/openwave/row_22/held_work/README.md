# Held pair work and its joint rung record on archived turns

The same upper-event pair gives identical additive work for coherent and copied preparations when the two ends replay their own recorded bookings. Those bookings can put energy into both preparations and make their joint rung records measurably different. At a hold of 128 sweeps and the three-tick placement, the computed total variation distance between the two joint laws is **0.35012**. The coherent-minus-copied difference in the mean product of the two rung readings is **+0.39640 rungs²**. Their two local means and sum are identical. [Design](DESIGN.md) · [Complete records](records.json)

## Same source and separate measurements

Use the authenticated level-202 sweep-48 upper receiver event, source port 11 and the two center placements at ports 1 and 9. The existing reciprocal key checks give **2 and 3 half-return ticks** on the same endpoints. The outward move is the recorded zero-turn appointment at sweep 54 and admits seven eighths of the commissioned far arm. Stop the hold after 0, 1, 8, 32, 128 or 512 sweeps following that appointment. The sweep order comes from the archive. The calibrated energy unit is the matter rung of the occupied-link comparison. The 512-sweep run uses 3,072 center and 2,560 source posted bookings at the near placement, and 2,560 bookings per end at the far placement. The archive reader verifies its original two-reader clicks against the original formation preparations before carrying the commissioned pair through the same local turns. [Range and source enrollment](../ranged_extraction/README.md) · [Original booking and reader replay](../collective_link/measure.py)

Each simulated station starts with (2^{42}) original source trials per bank. The receipt retains failed reference or face trials, route stays, rejected link-plus events, lower receiver readings and held placement refusals. Separate matched banks read preparation rungs, held rungs, four cold taps and four conjugate-basis analyzers. These are seeded samples of the finite instruments. The inputs carry one total matter rung in all the admitted arms. An independent cooldown cohort reads each of four signs, each of four cold stocks and the terminal residual at each end. Both arms of the sign controller use the same pointer clearing operation. The recover arm credits the receiving reserve, and the dump arm records the spent rungs separately. [Executable acquisition](__main__.py) · [Independent count decoder](verify.py)

| Held sweeps | Common increase of held material at 2 ticks, rungs | Common increase at 3 ticks, rungs | Joint rung total variation at 2 / 3 ticks |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 / 0 |
| 1 | 0.10792 | 0.15034 | 0.15204 / 0.16886 |
| 8 | 0.87649 | 1.32080 | 0.30034 / 0.22203 |
| 32 | 0.34122 | 0.88066 | 0.11577 / 0.02383 |
| 128 | 1.17622 | 1.35023 | 0.25647 / 0.35012 |
| 512 | 1.15073 | 1.57154 | 0.07759 / 0.04529 |

The table gives the exact detector law rounded at the displayed precision. The sampled 128-sweep far product contrast lies within **[0.38721, 0.40528] rungs²**, the envelope over both stations' simultaneous intervals. Across both placements and all waits, the envelopes of paired holding-work and cooldown sign-debit differences are **[−0.00862, 0.00908] matter rungs** and **[−0.01677, 0.01757] sign rungs**, respectively. Each quoted difference propagates the two order-one bounded count intervals. The matter and sign rungs have independent Ramsey calibrations of approximately 0.33630 and 0.28560 radians per comparison period. The ensemble means of each material and sign read are identical between paired arms, so the energy calibration preserves that equality. Parking the dwell turns gives zero material increase and joint-rung contrast throughout.

## Material accounting and the colour check

At each placement the two retained material turns use the separately posted endpoint histories. Applying those local turns to the pure and copied pair preserves their two matched local reductions. Their sum in the common calibrated rung units is therefore identical across the two preparations at every held reading. The joint probability can differ because each rotated local observable can mix the two prepared levels. The four cold taps preserve every held rung in either a measured store or the residual. Each independent cold contact moves a nonzero rung with probability one half, so four taps capture 15/16 of the held material in expectation. Recuperation returns every commissioned sign rung to the reserve. Dumping changes the reserve by the number of recorded negative signs, with equal mean cost in the coherent and copied arms. [Finite marginal and work identities](HeldWork.lean)

The independent conjugate-basis comparison gives trace-pair fidelity **2/3** on the coherent pair and **1/3** after its link-level record is copied. The corresponding bound for separable states is 1/3. Both preparations have equal one-port energy and occupation records, so this is an operational pairing check at both placements. The transported phase frame is commissioned. An independently calibrated near-centre Cartan bypass on the 128-sweep held half gives a preparation-sensitive fringe, but its difference from a neutral stock is accounted for by the phase plate's departure from the exact centre. At the exact-centre control, both sources give the same probabilities (1/4) and ((2-sqrt3)/4) in the two quadratures. Sharp comparisons on a single occupied arm cancel the scalar phase. The same-source colour test for confinement requires an independently established source-linked centre action with a discriminating neutral control. [Calibrated Cartan reader](../lean_10m_evidence/retained_colour_bypass.py)

The material ledger and the commissioned tap switches close on every accepted cohort, including its residual energy. The stage uses fixed posted turns, with matched preparation and a copied-link intervention. The original drive behind those turns and its response to a dynamically rebooked pair are unpriced by this tape. A complete connected-work claim requires those costs and an independent physical rod on the same pair, with a source-specific colour read and a mobile screening control. [Earlier binary screening instrument and its distinct domain](../mobile_screening/README.md)

From the repository root, replay with

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_22.held_work
python3 -B model/candidate_laws/mamenas_visser/openwave/row_22/held_work/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_22/held_work/HeldWork.lean)
~~~
