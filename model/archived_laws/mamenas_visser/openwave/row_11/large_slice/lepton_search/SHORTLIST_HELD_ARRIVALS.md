# Charged donor comparisons on the 1,000-sweep archive

All 16 shortlisted donors supply a chronological marked-gateway and clear-seam appointment in each of two panels. Read-only archive queries reproduce 512 enrollment click bits and agree on both copies of 128 gateway sign banks. The queried payload is 11,200 bytes plus archive headers. Across eight reporting sweeps per donor, the receiver seam is fixed by the registered sector words and ordered labelling. For each panel the first strictly increasing appointment pair with positive clipped settings fixes the two contacts. [Archive donor enrollment](archive-enrollment.json) · [Appointments and retained observations](shortlist-held-arrivals.json)

The follow-up prepares one of three marked clock lines at the donor port and a clear ground reference at each of two receiver ports. Two simulated stations retain both comparison signs and read the mark location and two separate clear lines. Each station also measures six phase gaps on the three local chronological clock words. All quoted work intervals use the independently sampled quadratures, with 99% simultaneous coverage across 384 gap comparisons. The additive balance is the three output energies minus the three input energies in radians per registered two-contact word. [Replayed observer protocol](shortlist_held_arrivals.py) · [Composed clock readout](composed_clock.py)

| Compared records | Active turns | Turns parked |
| --- | ---: | ---: |
| Prepared starts | 50,331,648 | 50,331,648 |
| Mark arrives across the gateway | 25,159,706 | 25,164,114 |
| Mark reaches the final receiver seam endpoint | 12,579,537 | 12,584,446 |
| Resolved downhill marked line and two excited clear lines, aligned grounds | 424,629 | 424,946 |
| Such records compatible with zero additive work | 0 | 0 |
| Resolved downhill marked line and two excited clear lines, signed phase origins | 351,929 | 351,484 |
| Such records compatible with zero additive work | 0 | 0 |

Every registered setting shows the downhill and two-excitation pattern in both arms. The aligned-ground active-minus-parked difference is −0.00000630 per start, within the simultaneous 99% counting interval [−0.00035132, +0.00033872]. Severing the first gateway gives exactly zero remote mark support. The minimum positive aligned-ground work bound over the resolved downhill options is 0.08619 radians per registered word. Events whose drop intervals overlap zero also give zero counts compatible with zero additive work. [Finite work balance](../../two_collector_work/TwoCollectorWork.lean) · [Counts and intervals](shortlist-held-arrivals.json)

If the three readings are the additive free energies and their changes close a conserved ledger with the apparatus, the positive balance is supplied work. Under that premise, the observed downhill products are excluded as zero-work charged decays on these appointments. The fixed-sector formation tape enrolls addresses and settings. The retained projections, source herald and terminal readout are a separate preparation. A species assignment requires an independently identified free carrier, neutral products and calibrated physical work on that preparation.

## Phase comparison on the matched bridge

Archive row 4,405,301 supplies four chronological seven-contact templates with the same `(8, 10)` endpoint generators and a clipped count of four. On each template, prepare opposite phase signs on each adjacent pair of source clock lines and compare the two arrival counts at the corresponding terminal quadrature. The minimum predicted signed contrast conditional on arrival is 0.61799 across both quadratures and line pairs. The minimum simultaneous 99% counting lower bound over both stations is 0.57890. The prepared dephased source gives exactly zero contrast, and parking the turns gives exactly one. Exact far arrival probability is 1/128 on the retained bridge and zero with the gateway severed. These comparisons resolve the phase of a transmitted mark on the retained bridge. A free-energy measurement needs a physical reference and work balance, and a mass measurement also needs same-arrival momentum. [Bridge bookings](candidate_bridges/bridge-confirmed-bookings.json) · [Phase counts](bridge-phase-read.json)

## Replay

Run from the RER checkout. The default shortlist replay reads the selected archive bytes in the receipt. Pass the private S3 URI and matching local topology from the simulation card to repeat the archive queries with an authorized `boto3` profile. [Simulation data and access](../../../../../../../docs/research/LSS202_DATA.md)

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
LAB=model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search
.venv/bin/python -B -W error -m "$LAB.shortlist_held_arrivals"
.venv/bin/python -B -W error -m "$LAB.bridge_phase_read"
```
