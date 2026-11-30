# Reversible reference charging at the archived source

On the level-202 cut, a retained seam loads the port-1 reference from port 8 on **half of all offers**. Offering a return on those same outputs recovers the original occupation word on **one quarter of all starts**. Both directions give the same probabilities in both load backgrounds and at all nine posted settings. The terminal sector reads show a matching loss at the source on every gain at the reference. The full inventory has no charging transition in either direction. [Frozen comparisons](DESIGN.md) · [Complete counts](records.json)

## What the two readers resolve

The initial marked ray comes from core row 6,396,870. The enrollment replays the captured formation words and the first two sweeps of signed banks and detector clicks for its owner and reciprocal neighbor. Port 1 receives the clear circular ray from the separate reference calibration. The port-3 spectator is prepared clear or marked. Forward and reverse ramps start on independently prepared sharp placements of the same rays. The two stations count a new offered return on the original retained outputs after their first sharp address read. They keep the first and return signs and the three terminal occupations. The ordinary delivered service preserves the address word on every offer. [Source enrollment and clock](../pair_removal_spectroscopy/README.md#native-exchange-with-an-independently-clocked-charged-reservoir)

For the retained circuit, the empirical fractions range over [0.49888, 0.50118] for the first move and [0.24906, 0.25087] for the first move followed by its return, per original start. Over a million starts per bank retain the stay outcomes. A separate orbital yes/no read distinguishes address return from ray recovery. At posted setting zero, all double transfers pass the orbital read. From four through eight posted negatives, the repeat turns recover both original rays on only **13.76–14.01%** of double transfers in the simulated counts. The supplied inverse recovery turn yields a joint match on every double transfer. The simultaneous 99% counting radius on each full-denominator fraction is at most 0.00280.

Adding a phase of 0.23 radians for each marked pair in the measured inventory changes none of the calculated charge and recovery probabilities. The common phase cancels within each fixed-total-inventory preparation, including on the three-visit coherent fringe. Applying the same phase only to one location alternative changes that fringe. The rule applies through consecutive retained offers and address records because the swap and both endpoint turns conserve the total. The finite conserved-sector action result also preserves all detailed-balance equations under reweighting by an arbitrary positive function of the total. Equal forward and reverse *relocation* rates therefore leave the relative reference cost between different total inventories undetermined. [Finite reciprocity and sector reweighting](../../../../../../Lean/Geometry/ConservedSectorAction.lean) · [Reference loading-cost identity](../pair_removal_spectroscopy/NativeReference.lean)

## Qualifying an inventory-changing work reader

The supplied converter pairs a clear receiver, an activated controller and battery rung $k$ with a marked receiver, an inactive controller and rung $k-m_b$, where $b$ labels the spectator background. On a valid forward trial the converter records the battery debit and a controller debit. The paired reverse event exactly credits the same rung words. Every refusal has zero shift. The battery offers five clock-spaced rungs, with fresh, independent samples of their temperature-dependent populations. Parked controller counts read its opportunity odds $a_b$. Separate clock banks calibrate both rung spacings. These are calibrated simulated work meters on the supplied converter.

If its forward and reverse rates are $f_b$ and $r_b$, summing the same admissible battery words gives $f_b/r_b=a_b\exp(-\beta m_b g)$, where $g$ is the measured battery spacing. The finite formula yields a rate-based contrast of $(m_1-m_0)g$ after activity correction. For each successful transition the direct work meter reads $m_b g$ plus one controller rung. That common controller debit cancels from the contrast. The count intervals propagate the separately estimated thermometer, opportunity and gap errors. [Finite loading contrast and return identity](ChargingContrast.lean)

| Supplied test | Cost contrast from rates | Cost contrast from direct debits |
| --- | ---: | ---: |
| Same shift and same activity | [−0.06929, 0.06828] | [−0.00190, 0.00190] |
| One extra loaded-background rung | [0.29355, 0.47554] | [0.37882, 0.38360] |
| Same shift, half the loaded-background activity | [−0.06183, 0.06565] | [−0.00190, 0.00190] |
| Converter cut | Zero forward and reverse events | Zero debit on all starts |

The intervals span the two stations and both temperatures, in radians per reference period. Without the measured activity correction the third test gives a log-rate cost contrast in [0.65629, 0.72730], around $\log 2$, despite unchanged work. The cut arm has no rate ratio. The reversible converter qualifies the work and activity test on its supplied interaction. Applying the finite rest-work implication on the registered source requires such a transition against a separately rated neutral reference on the actual preparation, or a theorem constraining the complete reference and controller cost across its inventories. OW-02 is Partial.

## Replay

From the repository root run

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.reversible_charging.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_02/reversible_charging/ChargingContrast.lean)
~~~
