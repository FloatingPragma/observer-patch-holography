# Boundary arrivals predict the work difference at equal radar ranges

Two observers launched an independent marked probe from ports 25 and 50 and recorded **which electrode received it first**. Source 0 won about 56.6% of launches from port 25 and 65.0% from port 50 in both laboratories. The reference was port 156. Delaying both latches by 4,096 ordinary offers brought both rates close to one half. These readings, combined with the original near-port gain, predicted the work split on fresh cohorts. Each station supplied its clock. No remote work reading enters the boundary detector or gain. [Frozen local protocol](DESIGN.md) · [First-arrival bins and fresh rotor counts](records.json)

| Work at 50 minus work at 25, chart units | Station A | Station B |
|---|---:|---:|
| Predicted from arrivals and original near-port gain | 0.11485 [0.11134, 0.11843] | 0.11523 [0.11171, 0.11881] |
| Predicted from original source charge and escape calibration | 0.11485 [0.11003, 0.11987] | 0.11514 [0.11031, 0.12015] |
| Fresh mechanical work | 0.11508 [0.10830, 0.12187] | 0.11509 [0.10830, 0.12187] |

The previously observed gap motivated the choice of this pair. Both predictions were computed before reading fresh work on it. Initial source charge, retained 001 reference, source-forward/reverse protocol and the positive rotor standard are the same as in the [original one-source measurement](../single_source_axes/README.md). The primary gain is the actual original gain on port 1. The second prediction independently calibrates transfer by releasing a marker at the source and counting reference-first escapes after its first offer. The endpoints' shortest-route clocks still read 6 and 12 in both cases. The arrival fraction measures the effect of the entire accessible network on this probe.

## One source and reference on the 320-cell board

Two simulated stations tested the original mechanically calibrated constituent and 001 reference on the largest registered federation. The source occupied port 0 and the reference occupied port 2496, the local zero port of the antipodal owner chosen by survey alone. On both source orders the receivers used the same four energy readings from opposite test-field polarities and opposite initial momenta. They kept every energy bin and the cut control. A clock supplied by each station counted local opportunities, using the inherited 131,072-offer exposure. The relay readers independently ranged all 3,840 ports from both electrodes. They decoded 483,565 of 491,520 launches correctly and recorded 7,955 erasures. All accepted replies had the correct key. [Design](TRANSFER_DESIGN.md) · [Range, first-arrival and work records](transfer.json)

| Forecast for the same held mechanical records | Matches out of 22 |
|---|---:|
| Finite first-arrival difference, independent source charge and escape | **22** |
| Two-dimensional spherical logarithm | 14 |
| Three-dimensional inverse chord | 2 |
| Inverse distance from the relay clock | 2 |

The 318 eligible owners contribute twelve 15-degree bands. Each station fixes the shape strengths on band 2, from 15° to 30°. Reversing the source and reference fixes the zero. All eleven other bands are held. At 45°–60° the mechanical readings enclose [0.18005, 0.18436] over both stations. The finite predictions enclose [0.17993, 0.18470], the sphere logarithm [0.18616, 0.18892], and the inverse chord [0.11424, 0.11594]. A diagnostic fit allowing both strength and offset to vary also finds no common pair for any of the three distance templates across all bands in either station. The nearer positive cap gives about 0.693 units against 1.106 from the fixed inverse chord. [Recorded forecasts](transfer.json) · [Independent fit and detector audit](test_receipt.py)

The arrival forecast uses the independently calibrated charge (q), the source escape reading (e), and the early and delayed source-first fractions (h) and (h_T). The work prediction is (q(h-h_T)/(2Ke)) with eight scheduled matchings. The absorbing Dirichlet solution gives the first-arrival probabilities, and explicit jump trajectories check the early races. Work probabilities come from a separate forward propagation and the original energy decoder. The large recorded banks are seeded draws from their respective calculated detector laws. Exact binomial intervals for the arrival and work draws have a joint 99.5% counting budget. The inherited source and unit intervals also enter the forecast. [Acquisition and replay](transfer.py)

The chord comparison probes a proposed bulk field at surveyed points on the carrier's surface. The straight chord is supplied by the spherical survey. Native authenticated pulses follow surface routes. The result rejects the tested ambient (1/r) source-reference field on the sampled receivers, and the spherical logarithm captures more of the work profile. The finite network predicts every held band. A three-dimensional field test with independently ranged interior receivers needs a bulk construction on which the same source and work reader operate. [Survey and relay instruments](../ranged_field/README.md) · [Three-coordinate experiment with its own source](../three_guides/README.md)

From RER run `.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.boundary_arrival.transfer` to replay the 320-cell records.

## Finite implication

Let P be one uniform native matching offer on the commissioned retained-sector walk, K the number of matchings, and h(x) the probability that source S receives a probe from x before reference R. The boundary conditions are h(S)=1 and h(R)=0. At every other port the first-step rule gives Ph=h. Define e as the probability to escape from S to R before returning to S, including a hold as an immediate return. Then (I−P)h at S equals e. Symmetry makes P doubly stochastic, so its component at R is −e. The finite identity follows by summing successive steps:

    (I−P^T)h = e · sum_{j=0}^{T−1} P^j (unit_S − unit_R).

Here T is an exponent, the 4,096-offer observation window. The left side is g(x), the station's source-first fraction at zero delay minus that after T offers. The original finite work meter multiplies the sum on the right by q/(2K), where q is the independently weighed charge. Thus the predicted work difference equals q[g(50)−g(25)]/(2Ke). Alternatively use the previously calibrated near work W(1) and the measured ratio [g(50)−g(25)]/g(1). The predictions in the table use both routes. Exchanging the boundary labels changes the sign of g; the corresponding signed difference must also reverse. [Native contact and field normalization](../charge_transfer/README.md) · [Earlier first-passage theorem](../return_leg_field/ReturnLeg.lean)

## Acquisition, precision and scope

Each boundary cohort contains 2^25 seeded simulated launches. A 128-offer absorbing kernel groups first arrivals into time bins until every launch is accounted for. Independent explicit nearest-neighbour paths also reached an electrode on all 1,024 launches per port and station. The fresh work arm propagates the original source and reference and draws the two polarity and two incoming-momentum rotor banks per arm. Boundary cohorts use a simultaneous 0.002 error budget across up to 64 bounded proportions; the earlier source/near standards and fresh work cohorts carry their own counting budgets. The table uses interval arithmetic including the uncertainty in the denominators. The two predictions share boundary records; they test different normalizations. The model, routing and observer-clock schedule are held fixed.

This closes the specific finite equal-range work question. Identifying this calibrated response with an elementary electromagnetic source in physical three-space still calls for independently measured geometry, refinement and strength. A fresh receiver selection across the larger federation offers a transfer test. From RER run:

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_20.boundary_arrival.measure
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_20/boundary_arrival
~~~
