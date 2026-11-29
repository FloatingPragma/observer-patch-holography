# Boundary arrivals predict the work difference at equal radar ranges

Two observers launched an independent marked probe from ports 25 and 50 and recorded **which electrode received it first**. Source 0 won about 56.6% of launches from port 25 and 65.0% from port 50 in both laboratories. The reference was port 156. Delaying both latches by 4,096 ordinary offers brought both rates close to one half. These readings, combined with the original near-port gain, predicted the work split on fresh cohorts. Each station supplied its clock. No remote work reading enters the boundary detector or gain. [Frozen local protocol](DESIGN.md) · [First-arrival bins and fresh rotor counts](records.json)

| Work at 50 minus work at 25, chart units | Station A | Station B |
|---|---:|---:|
| Predicted from arrivals and original near-port gain | 0.11485 [0.11134, 0.11843] | 0.11523 [0.11171, 0.11881] |
| Predicted from original source charge and escape calibration | 0.11485 [0.11003, 0.11987] | 0.11514 [0.11031, 0.12015] |
| Fresh mechanical work | 0.11508 [0.10830, 0.12187] | 0.11509 [0.10830, 0.12187] |

The previously observed gap motivated the choice of this pair. Both predictions were computed before reading fresh work on it. Initial source charge, retained 001 reference, source-forward/reverse protocol and the positive rotor standard are the same as in the [original one-source measurement](../single_source_axes/README.md). The primary gain is the actual original gain on port 1. The second prediction independently calibrates transfer by releasing a marker at the source and counting reference-first escapes after its first offer. The endpoints' shortest-route clocks still read 6 and 12 in both cases. The arrival fraction measures the effect of the entire accessible network on this probe.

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
