# Where does the central observer's horizon lie?

The Level 202 observer continued receiving previously unseen origins after the first slice ended. We checked its two journals at the same native address and seed. All 9,710,871 records through version 2,582 agree in origin, sharp load, arrival version and receiving port. At version 2,583 the observer recorded 7,506 new origins. The wider slice supplies 3,402,845 new origins in total through version 3,000. This rules out the earlier reporting cutoff as the end of information reaching this observer. The wider archive also ends with an open dependency window. In the complete Level 13 run, observer 0 sealed after receiving readings from 1,338,637,098 origins. Its seal certifies completion of this sharp-load relay. [Measured records and controls](horizon_readout.json)

## Can the intake of records measure a horizon area?

The OPH cosmology paper gives a measurement on the four-dimensional static de Sitter branch. A causal diamond has endpoints on one observer's proper clock and a maximal round cross section, its waist. If the durations of two such diamonds are T and 2T, their proper waist areas satisfy

    A(2T) = 4 A(T) / [1 + A(T)/A_H]².

Any positive finite horizon area A_H therefore requires A(2T) < 4 A(T). A simple proposed reader assigns one equal area to each distinct received origin and one equal proper-time interval to each journal version. Neither choice requires looking inside an observer. Both conversion constants cancel in the inequality. We tested doubling at versions 16, 32, 64, 128, 256, 512 and 1,024. The counts include the observer's own initial reading. Omitting that reading increases each reported excess over fourfold growth by three.

| Named receiver | Origins through version 1,024 | Origins through version 2,048 | Excess over four times the first count | Doublings above fourfold |
|---|---:|---:|---:|---:|
| Level 202 central observer | 1,523,685 | 6,107,011 | +12,271 | 7 of 7 |
| Level 13 observer 0 | 1,270,389 | 5,090,142 | +8,586 | 6 of 7 |

This specific area and clock assignment fails on both carriers. The result concerns accumulated origin reports. The proper area of a diamond requires measurements of its cross section, and a duration ratio requires the central observer's physical clock. Neither is reported by this first-arrival instrument. A level 13 material clock control did acquire a separate appointment, while observer 0 had zero paired clock samples at the journal updates. [Double-duration theorem and inverse](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L270) · [Clock audit](../../runs/level13-observer0.json)

## What one receiver's incoming times leave free

Even granting a common emission instant and constant proper time per version, the times alone admit any static horizon radius R if source distances are unknown. For each tag arriving at time t, place its stationary emitter at areal radius r = R tanh(ct/R). The radial null travel time on the static branch is (R/c) artanh(r/R), which returns exactly t. Tags, ingress bins and sharp readings can be kept as the original records in each comparison. A flat radial model with r = ct gives the same times. The executable control applies two different horizon radii to every occupied version in both archives. This construction addresses one receiver's incoming times. An independent range, prescribed source distances, or inter-station optical comparisons can distinguish the constructions. [Static-patch metric](https://arxiv.org/abs/1109.4942) · [Control outputs](horizon_readout.json)

## The observation that would identify the area

Time two round diamonds of durations T and 2T with the same central clock. Independently determine the proper area of each waist, for example by integrating measured area elements over calibrated angular pencils. On the static branch these two readings determine

    A_H = A(T) / [2 sqrt(A(T)/A(2T)) − 1].

Use this inferred area and the measured second waist to predict a third at 4T. In the exact positive control two calibrated areas 25 and 25,600/289 in common area units recover A_H = 400 and predict the independently generated third waist. In the observer experiment, carry area and clock uncertainty through the inversion. When the doubled waist is indistinguishable from four times the first, the data allow arbitrarily large horizon area. Compare a resolved area with the whole-screen calibrated area and check the physical branch on those same records. The theorem then yields Lambda = 12 pi / A_H and supplies the vacuum acceleration under its Einstein premises. This local route uses no BAO or CMB estimate. [OPH physical horizon and vacuum implications](../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L155)

Run with Python 3.11 or later and NumPy. The two Level 202 archives and receipts are in the v3 runs directory. Supply the public Level 13 journal and run from the RER checkout.

~~~sh
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_readout.py --level13-journal /path/to/level13-observer0-journal.npz --verify
~~~

[Level 13 receiver journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level13/level13-observer0-journal.npz) · [Replay source](horizon_readout.py)
