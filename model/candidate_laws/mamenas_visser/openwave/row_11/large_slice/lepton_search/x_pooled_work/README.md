# Pooled X work on an independent native clock

After a complete field refund, a second native turn gives orbital work
fluctuations against the first turn's clock. Both stores balance the
work on every recorded event. Pooling the two paths and changing their
relative phase leaves this work law unchanged. The signed mean is zero.
Changing the reference to the second turn's own clock gives zero work
on each event.

## Read both endpoints after the refund

The source is the original X at port 8, row 6,396,870, in the 10M
Mamenas–Visser run. The replay verifies 1,488 recorded signs and 240
terminal bits. On the supplied retained comparison, sweep-1 paths
8→6→10→11 and 8→7→10→11 each deliver that X on the same all-plus word.
They restore the identical cold field and common store of 639/512 in
the field instrument's units. The comparison keeps both routes, their
refusals and all work outcomes. It pools the route arms before
interpreting any energy readings.
[Pinned X provenance and refund](../x_refund_fringe/receipt.json)

At port 11, independently read the marked orbital clock on the held
sweep-1000 10–11 seam at byte 0x18. Separately read the clear clock on
the same booking. Their adjacent gaps are 0.217079 and 0.568319
radians per booked service, respectively. The second native turn is
the 2–11 seam at byte 0xfe on the same archived sweep. It rotates
the tagged X at 11 and the clear partner at 2. Both of its clocks
are measured on separate matched references.

Keep the 10–11 clock as the reference at both endpoints, enroll the
initial lines and meter the basis change driven by the 2–11 turn.
Each endpoint uses its own supplied five-rung store, initially in the
central line. The finite lift acts within complete material-plus-store
rung shells. The detector keeps independent initial material, final
material and store readings at both endpoints. In a separate bright
control a supplied drive takes the prepared low marked line to the
high line and spends two rungs.
[Finite work-store instrument](../../mass_calibration_leptons/bridge_work.py)

## Compare the complete, unselected laws

The exact pooled law gives nonzero work on 8.9621% of the qualified
X turns and 16.7978% of the clear turns. Both stores supply or receive
the measured signed rung difference on every admitted event. The
positive and negative outcomes balance for each source route and in
the pooled bank. Across two stations and three relative phase settings,
the mean magnitudes are within 0.00054 rungs of zero, with simultaneous
counting half-widths below 0.01119 rungs.

Relative phases of 0, π/2 and π give identical joint probabilities for
all of the pooled work records. Applying the first native turn on its
own ruler gives exact zero work on both endpoints. The second turn
also gives zero on its own rulers. The independent store resolves
exchange on the changed reference and closes that orbital work ledger.

A matched cohort measures the second turn's final lines with the
two-point work meter detached. The X middle-line probability is
0.86853 in this cohort and 0.80274 with that meter active. The clear
partner similarly changes from 0.49278 to 0.20109. Both comparisons
resolve the meter's effect on the terminal probabilities. This is
an orbital work comparison on a fixed measured reference. A physical
momentum and an independently calibrated free motion energy on the
same native arrival remain open.
[Finite pooling, paid work and measurement implications](PooledWork.lean) ·
[Physical mass-shell premise](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

From the RER root, verify the [receipt](receipt.json) in place.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_pooled_work
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_pooled_work/PooledWork.lean)
```
