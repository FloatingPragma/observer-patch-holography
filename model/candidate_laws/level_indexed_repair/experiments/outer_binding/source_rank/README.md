# Seven preparations distinguish an extended binding response

**Measuring the work on seven individual bins could not distinguish the mounted radial binding from a source that acted on only one linear combination of bins. Paired preparations distinguished them.** Even if the source can shift the energy zero of every reading, its measured interaction must act on at least **six independent directions** in this seven-dimensional aperture. This is a constraint on the effective response one source produces. A single physical source can meet it by acting across the aperture. [Paid comparison](books.json.gz) · [Reader and all 91 controls](read.py) · [Replay](replay.json)

## 2a · The shared work readings

Use the s channel of the 4,095-bin chamber, its two end walls, and a common short-dwell work meter. Commission seven orthogonal localized preparations at bins 2, 4, 8, 16, 32, 64 and 128. For each pair prepare four equal superpositions: relative phases 0, π, π/2 and −π/2. Measure all 91 preparations with the source off, with the original binding, and with a deliberately nonlocal rank-one source. This rival is tuned to reproduce the original seven localized mean energies.

Ada and Bea independently receive the signed survival quadratures at 1/8,192 and 1/16,384 chamber dwells on complete Level 4 and bounded Level 202. They reconstruct each work reading to 0.002334 chamber units. All seven localized differences between the two source settings are below 0.000326. They are unresolved. The largest difference on a measured cross term is 5.6533. On the rank-one mounting an explicit rational rank-one matrix fits all 91 source contrasts with maximum error below 0.00242, inside the allowed 0.004668. On the binding mounting the same class is excluded. [Protocol](PLAN.md) · [Work meter and native acquisition](acquire.py)

## What the comparisons force

Let $D$ be the compression of the source-on minus source-off energy operator to these seven bins. The single-bin differences give its diagonal. For a pair, half the difference between the positive and negative superpositions gives the real part of $D_{ij}$. The two opposite quarter turns give its imaginary part, with sign set by the order of the bins. No locality, reality of the matrix entries, radial shape or uniform hopping is assumed in this reconstruction. The same fixed Hermitian operator on each arm, coherent preparations and the commissioned work calibration with operator norm bound 1,024 are premises.

Each matrix entry is enclosed from the two arms’ work errors. For each row the reader adds a bound on the absolute values of all six off-diagonal entries to the diagonal error. The seven resulting Gershgorin intervals on the real line are disjoint. Each consequently contains one eigenvalue of $D$.

| Ordered response | Enclosing interval in chamber units |
| --- | ---: |
| 1 | −8.043 to −7.953 |
| 2 | −4.042 to −3.952 |
| 3 | −2.042 to −1.952 |
| 4 | −1.041 to −0.952 |
| 5 | −0.541 to −0.452 |
| 6 | −0.291 to −0.202 |
| 7 | −0.166 to −0.076 |

The entire tested subspace has negative source work in the mounted zero. Its closest two enclosed eigenvalues remain separated by more than 0.03677. After any common shift $D-\lambda I$, at most one eigenvalue can vanish. The compression therefore has rank at least six, and so must the full shifted interaction acting before projection. The unknown zero here applies to comparing the inferred response operators within the calibrated work experiment. The negative signs refer to its unshifted common meter.

For **OW-31**, this gives a distinguishing target for an explanation of the chamber’s binding. A single-level price change at a contact, even with an arbitrary coupling vector across all seven preparations, cannot reproduce these measured work comparisons. A localized source generating an extended effective interaction remains possible. The ordinary experiment in which a late admission at 389 reproduces the probe discount is a different preparation; no rank or spatial dictionary transfers between its books and these chamber books without an additional measurement. [Ordinary central capture and delayed-source control](../../particle_identification/pair_capture_work/central_source/README.md) · [Two held spectra from local work](../../energy_closure/work_spectrum/README.md)

Run `python3 -IBS read.py` to check the notebook clocks, both source controls and the rank bound. Run `python -IB acquire.py` with the candidate’s native dependencies to reproduce the three acquisitions on both mountings.
