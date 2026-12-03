# Weak-charge fluctuations in the Level 202 safe zone

The radius-3,000 Level 202 archive contains 24,723 distinct bookings in which a receiving station read the chart-corrected weak $Z$ outcome of an original pair. There were 12,322 outcomes of code charge −1 and 12,401 of code charge 0. These are two components of one weak doublet. Each counted booking has matching source, active receiver and original partner records inside the certified core. Only the active receiver contributes to the spatial statistic. Combining both ends of a prepared singlet would introduce charge compensation by construction. In the idle, parallel-$Z$ control, all 53 original partner pairs recorded opposite bits. [Formation and detector protocol](../../openwave/row_09/witnessed_pair.py) · [Level 202 receipt](../../runs/level202-r3000/level202-central.json)

The comparison uses four sizes of complete native parent patch. For each patch we subtract the expected net charge given its detector count. The table reports the sum of the squared deviations divided by its expectation after permuting the outcomes over the same detectors. A ratio below one means less variation between patches. The Level 13 comparison covers the first 1,048,576 native addresses, with 1,929 eligible readings and five of five opposite idle paired outcomes. Its sampling uncertainty is substantially larger. [Inputs, coverage and permutation intervals](results.json)

| Native cells per patch | Level 202 ratio | Level 202 two-sided $p$ | Level 13 ratio | Level 13 two-sided $p$ |
| ---: | ---: | ---: | ---: | ---: |
| 64 | 1.0002 | .946 | 1.0085 | .432 |
| 256 | 0.9999 | .994 | 1.0151 | .568 |
| 1,024 | 0.9623 | .004 | 1.0214 | .636 |
| 4,096 | 0.9418 | .020 | 0.8679 | .138 |

The initial comparison used 999 fixed-seed permutations per scale. The 1,024-cell result alone passes the 0.00625 Bonferroni threshold for the eight comparisons in this test. The observed patch occupancy and total charge are conserved under every permutation. A synthetic control distributes the same negative outcomes nearly in proportion to each patch population, down to integer rounding. Its fluctuation falls below all 999 shuffles at every scale on both releases. These reference intervals describe conditional randomization in the two fixed preparations. They cannot estimate between-universe variation.

We checked the 1,024-cell hint in the recorded raw comparator cohort at the same 24,136 in-patch bookings. Its fluctuation ratio is 0.9942 ($p=.6236$). Repeating the corrected comparison with 9,999 permutations gives $p=.0020$. Splitting the certified patch at the median native address gives ratios of 0.9418 and 0.9826 ($p=.0010$ and $.3186$). These are follow-ups within the one preparation. [Diagnostic results](results.json)

The source formula accounts for the hint. Given just the run seed and source address, detector streams 54 and 56 reproduce **every active raw and corrected bit** in both releases, including the copies actually read by the receivers. That is zero mismatches across 24,723 Level 202 bookings and 1,929 Level 13 bookings for each comparator. In a singlet each member is individually unbiased. The registered assay draws that marginal locally and puts the angle-dependent correlation in the original partner's read. The 1,024-cell deficit is therefore a property of this sample of local comparator draws. It supplies no additional evidence of charge screening. [Registered sampler and partner comparison](../../coupled/coupled_run.cpp) · [Receiver-copy and sampling replay](charge_fluctuations.py)

## What an observer could infer

This survey compares station records across the patch. The Level 202 central journal contains 13,113,716 tagged initial sharp readings through version 3,000. The central station's own material record at native key offset 1,597,151,118 has payload 0 and terminal status 2 (“no single stock”). Its three incoming terminal-copy slots and its own active and held-partner detector fields all contain the absence sentinel 255. This observer has no recorded terminal weak-charge measurement. Its tagged initial readings carry neither these other stations' detector outcomes nor a time-dependent electric potential or local energy distribution. The material survey supplies one booked comparison per accepted source. It gives neither a bath temperature nor an observed sequence of plasma phases. Versions index successive acquisitions of earlier facts. Timing a phase transition would require a clock comparison for the evolving response. [Central material bytes](results.json) · [Row schema](../../coupled/row_schema.json) · [Central history](../../RUNS.md) · [Individual observer sensitivity to detector interventions](../../particles/individual_readout.md)

A discriminating experiment would compare a probe's locally recorded field or force with a source charge switched on and off, in the medium and in a matched dilute control. Several independently measured separations at matched local clock readings would test whether the medium shortens the interaction range. A second test would ask if the same charged medium exhibits a reproducible longitudinal collective oscillation. The current Level 2 intervention varied 156 registered source words against idle and 24 receiver analyzers at each of four enrolled source–receiver separations. All 14,976 remote receiver records stayed unchanged, while changed sharp loads arrived at the predicted versions. That assay constrains these source words and receivers. A source-sensitive instrument and repeated calibrated local readouts would make a plasma test at either large level physically interpretable. [Intervention results and controls](../../observer_tests/photon/README.md)

## Reproduction

From the RER root, provide the Level 202 radius-3,000 geometry/material directory and the Level 13 material archive directory holding `manifest.json` and `records/00000.jlh`. The script authenticates the source files before reading them. The Level 13 material digest is tied to v3 by its exhaustive identity receipt. [Archive locations](../../../../../docs/research/LSS202_DATA.md) · [Level 13 identity](../../runs/level13-material-identity.json)

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.thermal_history.plasma.charge_fluctuations LEVEL202_DIR LEVEL13_DIR --verify
```

For $N$ reads, signed bit mean $m$, occupancy $n_j$ and signed-bit sum $s_j$ in patch $j$, the reported ratio is $\sum_j(s_j-n_jm)^2/[(1-m^2)\sum_j n_j(N-n_j)/(N-1)]$. The signed bit equals twice the code charge plus one. Spatial comparisons use only complete refinement parents inside the reporting region. Their sizes count native cells and have no proper-distance or simultaneity calibration. [Executable comparison](charge_fluctuations.py)
