# Row 9 clock resolution on exposed guides

The original full-grid development detector retained each positive diagonal Fourier bin below the independently calibrated parent threshold. Its conservative bound failed at 45 dimers. We tested the one-bin margin after seeing that failure. This retrospective replay compares zero, one and two bins of margin on the exposed 23- and 45-dimer guides and the exposed $4n$ and $9n$ appointments. [Original development receipt](../confirmation/development.json)

## Observer records and inference

On either aperture, observers read four native period registers of size 2048. Distinct diagonal labels $(j,j,j,j)$ are disjoint outcomes of one measurement. The full tape retains both parent words, both charged exits and the balanced exit, the vacuum and nonvacuum clock exits for every positive diagonal bin below the parent threshold, and the combined remainder. A control omits the parent read. The warm, cold, cut-restored and independent injected-bath arms are retained on the inherited bath and the separately prepared product of native $X=+$ dimers.

The margin $m$ keeps every positive bin with $(j+m)\Delta < a$, where $\Delta=2\pi/2048$ and $a$ is one tenth of the independent lower parent phase. Bin eligibility uses that parent threshold and grid spacing alone. Each replay on a given arm uses the same counts. The three rules admit four, three and two bins at both exposed lengths. The zero-margin computed centers reproduce the archived contrasts within $1.74\times 10^{-17}$ before adding the grid allowance.

The Frobenius norm of the off-light annihilator rows gives a uniform bound across the retained bins. The error in the neutral aperture contributes the opening allowance $1-c$. The parent-branch upper probability scales both terms in amplitude. The separate preparation, cut-restoration, analyzer and arithmetic allowances enter the full amplitude budget. Counts are synthetic launches from the nonnegative $2^{48}$ quantization of the computed joint law. The receipt keeps signed numerical centers and their grid differences. The greatest $L^1$ difference was $3.12\times10^{-14}$ across the 128 event banks. Every reported count interval includes this numerical contribution for its bank and uses a two-sided Bonferroni budget of 400,000 comparisons.

The repeated-count calculation treats the quantized computed law and independent parent clock as fixed. For each proposed bank size it bounds the hot joint count below and the two background joint counts above, and bounds the parent-branch counts above in all three arms. Their six binomial tails have a combined probability at most 1%. If the source excess clears zero even at those count endpoints, the model therefore gives at least 99% repeat probability of resolving that contrast at that bank size. The count confidence and the repeat probability are different quantities. [Replay source](run.py)

## Outcomes

Each entry gives the lower parent-source excess per original start at $2^{32}$ simulated starts per arm, using the smaller lower bound across the two mouths. The exact computed and repeat-count comparisons are in the full receipt. [Compressed count receipt](results.json.gz)

| Dimers | Hold | Bath | Zero bins margin | One bin margin | Two bins margin |
| ---: | ---: | --- | ---: | ---: | ---: |
| 23 | $4n$ | Inherited | $5.6850\times10^{-4}$ | $5.6850\times10^{-4}$ | $2.8897\times10^{-7}$ |
| 23 | $9n$ | Inherited | $6.0032\times10^{-4}$ | $6.0032\times10^{-4}$ | $3.1141\times10^{-7}$ |
| 23 | $4n$ | Isolated product | $2.3266\times10^{-5}$ | $2.3268\times10^{-5}$ | $2.0198\times10^{-9}$ |
| 23 | $9n$ | Isolated product | $2.5589\times10^{-5}$ | $2.5591\times10^{-5}$ | $1.3899\times10^{-9}$ |
| 45 | $4n$ | Inherited | $-2.2763\times10^{-2}$ | $4.4774\times10^{-5}$ | $4.6423\times10^{-5}$ |
| 45 | $9n$ | Inherited | $-2.2760\times10^{-2}$ | $4.4395\times10^{-5}$ | $4.6036\times10^{-5}$ |
| 45 | $4n$ | Isolated product | $-1.8449\times10^{-2}$ | $-4.7066\times10^{-9}$ | $7.2259\times10^{-8}$ |
| 45 | $9n$ | Isolated product | $-1.8763\times10^{-2}$ | $-3.3973\times10^{-9}$ | $7.5047\times10^{-8}$ |

At 45 dimers on the isolated product, the one-bin computed lower excess is $3.37\times10^{-8}$ at $4n$ and $2.87\times10^{-8}$ at $9n$. The seeded $2^{32}$ count banks are inconclusive. In the tested count series, $2^{34}$ gives the conservative 99% repeat guarantee at each mouth and hold.

With two bins of margin, the seeded comparisons resolve at every exposed length, hold, mouth and bath. At 45 dimers the two-bin margin reduces the off-light amplitude bound to $1.25\times10^{-5}$ from $1.37\times10^{-4}$ at one bin and $0.157$ at zero. At 23 dimers the two-bin rule leaves fewer detections, so repeat resolution of the isolated product at 99% also requires $2^{34}$ in the tested series. Every omitted-parent count comparison remains inconclusive.

These controls show that the observed light and parent association survives a detector that reads several bins selected by calibration and a bath of individually prepared dimers. The two margins were explored with the zero-margin failure known. Resolving their dependence on the guard and pulse choices or qualifying a prospective held result still requires the corresponding evidence. [A6 and held test terms](../TASK_DRAFT.md)

## Reproduce

Run from the workspace root with the nominated RER environment. Pass `--rer PATH` for another equivalent checkout. The command checks the exact confirmation source digests and writes a fresh receipt when supplied an unused destination.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
reverse-engineering-reality/.venv/bin/python -B -W error \
  openwave/row_09/clock_resolution/run.py --output /tmp/row09-resolution.json
~~~

The decompressed receipt SHA-256 is `967c198a30d3913303a0b508734c639c87b20856f1f3e4acfa35f4ab1f99d7d2`.
