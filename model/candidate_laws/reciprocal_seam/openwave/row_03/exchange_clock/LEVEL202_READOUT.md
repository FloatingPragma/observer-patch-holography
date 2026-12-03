# What the Level 202 observers read after formation

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

Two archived observers, **1597149965 and 1597149967**, agreed on a strict birth at rank 1. The material archive and hashed gateway table locate the shared seam at their ports 10 and 8. We replayed that birth and compared the original weak signs and the locations recorded by terminal detectors. The detectors run on separate copies and all vacancy outcomes are kept. [Authenticated input](../level202-contacts.json) · [Signed counts and station clocks](level202-readout.json) · [Executable](slice_readout.py)

In the ordinary repair replay, observers at every completed event recover the same conditional weak correlations. The first written vacancy contact moves half the weight away from the original aperture. The exact unconditioned X/X contrast drops from 1 to 1/2 and returns to 1 when the service closes. The sine quadrature stays zero. A supplied quarter turn makes the sine reading 1 in the matched detector. [Ordinary readouts and positive control](../README.md)

## The separation starts changing without a launch read

We opened the shared birth seam and all 60 internal seams of those two cells for continuous exchange. The terminal location detectors record the port of each stock. Comparing those recorded locations with the aperture’s list of open seams gives the adjacency count. No launch sign, initial kick or carried hand was added to the pair. Separate model station hands date each comparison. These are instrumented replays on the archived preparation. The published primary archive itself records discrete services.

| Elapsed pulses read at both stations | Adjacent placements in 262,144 trials | Fraction | Raw Y/X product mean at the birth mouths |
| ---: | ---: | ---: | ---: |
| 0 | 262,144 | 100.00% | +0.00056 |
| 3 | 230,790 | 88.04% | +0.00015 |
| 6 | 228,137 | 87.03% | +0.00068 |
| 12 | 189,270 | 72.20% | −0.00106 |
| 18 | 202,931 | 77.41% | −0.00031 |
| 24 | 239,419 | 91.33% | −0.00371 |

The exact two-stock propagator gives several frequencies in the separation. A constant plus a single sinusoid would satisfy $P''(0)P^{(6)}(0)-P^{(4)}(0)^2=0$. The exact value here is $195575/16$ in generator units. An independent sparse calculation on unordered port pairs reproduced the probabilities and the derivative identity. The exact relative weak sine remains zero by exchange symmetry, with sampled values consistent with zero at every stop. On the isolated birth seam, the observers recover about 0.992 rad per exposure unit **after** selecting a partner launch sign. Both signs are retained and their conditional beats are opposite. [Earlier one-cell test and launch controls](README.md)

The [phase-erasure test and finite proof](REPAIR_INTERFERENCE.md) reproduce the original two-cell separation counts from interference between distinct exchange energies. On the later vacancy seam, a matched mid-run control switches between opposite fringes. Pooling over the retained choice makes the position record flat.

## What the collider read on the charged candidate

We also replayed Level 202 footprint **4293383343** in the LDC. With no inward swap or compact herald, the terminal return pointer already sees a changing phase relative to the launch reference. Its quadratures go from about $(1.000,-0.003)$ at launch to $(-0.192,-0.841)$ at exposure 0.5, then $(-0.244,+0.315)$ at exposure 4. The decreasing visibility distinguishes this prepared orbital return from a fixed-amplitude single-frequency line. An independent spectral check gives energy variance $5/4$ on the published aperture for that unheralded preparation. [LDC return without conversion (archived apparatus source)](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/campaign-herald.html)

After a single inward swap and a yes from the compact detector, the separate accepted branch has a sharp return frequency. The observer measured **3.00266 [2.94590, 3.05941]** in exchange units. The independent seam survey read **3.02556 [2.74338, 3.30774]** against the guide reference. At exposure 0.5, the accepted X counts were 2,931 plus and 2,559 minus. The accepted Y counts were 5 plus and 5,499 minus. The full records account for every rejected preparation. This is a real follow-up to the strict birth with an actively selected orbital and a launch-reference phase comparison. [LDC preparation, readout and audit](https://github.com/muellerberndt/large-defect-collider/blob/0c9ce43a87c16bf4dabc0dceb2ba740bc99a2d0e/science/BIRTH_HERALD.md) · [LDC replay of the accepted branch (archived apparatus source)](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/campaign-herald.html)

The birth-initiated orbital motion and the selected frequency are both reproducible. The native internal oscillation and the proper-time and rest-energy attachments required for Row 3 still need evidence on the same excitation. [Filing audit](../CLAUSE_AUDIT.md) · [Carried-hand comparison](../local_clock_fringe/CLOCK_AUDIT.md)

## Replay

From the RER root in its Python environment:

```sh
OPENBLAS_NUM_THREADS=1 python -B -m model.candidate_laws.reciprocal_seam.openwave.row_03.exchange_clock.slice_readout
```

Add `--material /path/to/material --ports /path/to/ports.u8` to reauthenticate the Level 202 contacts and material mouths against the public archive. For the collider trials run from the LDC root:

```sh
node tools/birth-herald.mjs --trial l202-4293383343-none-unheralded
node tools/birth-herald.mjs --trial l202-4293383343-source-herald
```
