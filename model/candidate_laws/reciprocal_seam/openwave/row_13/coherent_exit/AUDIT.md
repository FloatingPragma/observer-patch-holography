# Independent check of the coherent exit bound · 12 December 2026

**The exclusion holds for one simultaneous round of disjoint full
exchanges with a per-route allowance.** On a resolved split, even perfect
erasure cannot give the detector score above seven at the stated caps.
The test leaves open ordinary breakup in which this signal disappears,
the origin of the three constituents and stability on release without
the interventions. It supports no upgrade on its own.

## Inputs and independence

I read the [design](DESIGN.md), [support proof](README.md), [exchange
reader](../contrast_floor/README.md) and [work bounds](../unconditional_breakup/PROOF.md).
The producer reproduced [receipt.json](receipt.json), SHA-256
`95867b24abfa8c673f3c91c7e3e83f67919d0f144c1a86398f7b5d640be74135`,
including the mounted archive check. All four producer tests passed.
The release is `20261203-electric-seams-v1`, Level 1, seed 2026120113,
manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

[My separate implementation](independent.py) imports no producer code.
It uses the deposited sphere and the [prior sharp receipt](../unconditional_breakup/receipt.json)
for the two site lists, inventories, radius bounds and earlier paths.
I accept the earlier calibration of those radii, source preparation and
common work reference. This check does not reacquire them. It reads
the new summary only to compare answers. Run from the repository root
with NumPy, NetworkX and SymPy.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit.independent
```

## Independent enumeration

I extracted 105 mutually enrolled edges, discarding unilateral offers.
For the neutral ten-site inventory in either preparation, the all-ones
matrix added to the full Laplacian allows an exact inverse. Multiplying
the original Laplacian by each resulting potential returns its measured
charge vector. For every edge I differenced the two squared potential
drops, allowing the residual correction on the initial field and
rounding down as in the study. The completed square bounds each
component of the displaced field after a free wait. Distinct edge
updates have no cross term in this difference.

I enumerated all cliques of the compatibility graph of exchange edges,
including nonmaximal cliques. Disconnection tests on the nine without
the probe gave 904 fixed and 2,325 further mobile choices for neutral,
1,330 fixed and 2,058 further mobile for positive. I combined histories
by occupied sites, probe and terminal charges, without retaining the
transported grouping. Canonical permutations of the nine sites give 280
partitions. For each valid grouped assignment I transposed every
pair of charges, discarding unchanged or invalid results. The full
adjacency has degree eight. Its restricted largest eigenvalues were
computed directly.

| Preparation | Allowance | Occupied sets with probe | Distinct supports | Largest numerical eigenvalue | Certified upper bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| Neutral | 0.000001 | 133 | 4,820 | 5.07942144 | 5.080 |
| Neutral | 0.050 | 171 | 11,438 | 6.85682168 | 6.860 |
| Positive | 0.000001 | 203 | 9,481 | 6.42494145 | 6.425 |
| Positive | 0.020 | 259 | 13,975 | 6.76333171 | 6.770 |

The displayed eigenvalues cross-check the producer's exact integer
certificates. For each positive witness v with Av ≤ b v the weighted
square inequality bounds the entire quadratic by b times the squared
norm. No symmetry of the conditional frequencies is needed. The
large-budget comparison undoing the 11–8 exchange is a valid control
with a supplied analyzer. It does not demonstrate a freely separated
lifetime. The larger caps were selected after inspecting the pilot.

Replaying the earlier overlapping bookings with their transported
groups gives maximum numerical eigenvalues 4.077684 and 4.000000
for neutral, 5.011572 and 5.011572 for positive, rounded outward at the
shown precision. The sharp-count upper numerators are 249, 278, 342
and 306 over 81, in fixed then mobile order. The terminal records have
at most two preimages and some have two. One distinguishing bit
suffices for classical reversibility if those grouped charge records
alone are kept. Field or controller records could distinguish more.

## Scope of the inference

The detector compares only valid assignment pairs at a fixed placement,
grouping and probe. Cauchy's inequality bounds each directed term by
the product of its two amplitude norms even when a field or a pointer
keeps some distinguishing information. An eraser that makes no new
material changes cannot enlarge the union of assignments. This is why
the work bound survives that erasure. A new material operation, a
different detector, feedback using a resolved field fluctuation, or
an allowance on the mean alone falls outside the argument. A battery
interpretation further requires the stated energy ledger to close.
No absolute mass, charge profile on the OW-14 guide or free binding
energy follows from this test.
