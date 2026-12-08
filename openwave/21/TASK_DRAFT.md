# Draft task (G1): row 21, Lorentz covariance

**Unfiled draft, on HOLD with the package.** This is no upstream task identifier, no registration and no owner authorization. Every result named below is already known. A run of this task is a reproduction of known results and claims no prospective test (cautions 7.10 and 7.45).

## Requested comparison

On Reciprocal Seam ([PIN.md](PIN.md)), reproduce the frame comparison C1 and the bounds C4 and C6 of [DESIGN.md](DESIGN.md#results-by-construction), each on its own construction, and report each separately.

## Gates

| Gate | Construction | Inputs | Pass | Reject |
| --- | --- | --- | --- | --- |
| G-1 | C1 | Measured stencil, h = 1/3, period 512, windings (9, 1, 3), seven receiving lines | Lorentz forecast error at most 0.0312 and the measured phase chart at most 0.03738 | Either error above its bound |
| G-2 | C1 | Same | Common time at the moving origin misses by more than the bound 0.03738 of the measured phase chart | A miss at or below that bound |
| G-3 | C1 | Periods 64, 128, 256, 512 | The Lorentz error falls with the period | Any increase |
| G-4 | C2 | 19-event chart, velocities ±3/5 | All 81 causal and 90 spacelike comparisons kept; first-update gap changes sign | Any changed comparison |
| G-5 | C4 | Level 6, every gateway enrolled, carrier 16, window 8, one face step per record | Sixth harmonic of F at the envelope peak below the 95th percentile of 2,000 random-bearing draws | Above it |
| G-6 | C4 | Same | J at twice the first-receipt range in all 300 pairs | Any pair off |
| G-7 | C6 | Neutral one-stock sector, 64-owner aperture | Every computed shell probability at or below its analytic ceiling | Any probability above it |

## Controls

Common time at the measured origin (C1); Galilean change of frame (C2); planted anisotropy at weight 0.8, shuffled bearings and shuffled reflector labels (C4); withheld tag (C6). A changed face update that breaks the isotropy of the range form Q on C1 is not run in the research record; a confirmatory task would add it with its outcome left open.

## Prior knowledge

Every gate value above was read off the research receipts before this draft was written. The C1 experiment was designed to measure Lorentz boosts. The C4 carrier, chart and floors were partly fixed after a first run. The draft fixes nothing that was unknown.

## Execution after a registration

1. Publish the source commit and the package manifest; record the upstream task identifier in a separate registration record.
2. Run `python3 -I -B openwave/21/headline.py` and the research replays named in [RECEIPT.json](RECEIPT.json) from a clean copy.
3. Keep every outcome, failures included, with the source hashes.
