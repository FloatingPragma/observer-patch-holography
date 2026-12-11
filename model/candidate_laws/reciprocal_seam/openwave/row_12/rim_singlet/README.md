# Can a third colour identify the two neighbours on the quark rim?

The lower and upper sides of Level 202 footprint 79044077650042 carry −e/3 and +2e/3 in the archived charge readings. Each side includes two +e/3 stocks. On matched fresh copies, the observer at row 248 tested the colours at 228, 248 and 200 together. The observer at row 200 tested 248, 200 and 20. Each asked whether the three colours combine to the fully alternating, colour-neutral singlet. The test uses six coherent orderings of booked exchanges on the two enrolled bonds. The aperture, route control and sampling are supplied. The original archive recorded the homes, charges and reciprocal gateways. [Detector records and native addresses](readings.json) · [Protocol](PROTOCOL.md)

| Preparation or sequence | Singlet detections | Exact probability |
|---|---:|---:|
| Left three, before any symmetry selection | 9,776 / 262,144 | 1/27 |
| Right three on fresh copies | 9,934 / 262,144 | 1/27 |
| Left pair prepared antisymmetric, same spectator | 28,930 / 262,144 | 1/9 |
| Left pair prepared symmetric, same spectator | 0 / 262,144 | 0 |
| Repeat an accepted left reading | 9,776 / 9,776 | 1 |
| Shift that aperture one place right | 1,091 / 9,776 | 1/9 |
| Return left after a successful shift | 124 / 1,091 | 1/9 |

For a third colour independently uniform over the three labels, the singlet rate equals one ninth of the pair's antisymmetric weight. The left initial rate bounds that weight at **30.2–37.0%**, rounded outwards at simultaneous 99% coverage. The registered charge-conditioned independent singles predict one third. A wholly antisymmetric pair predicts one. Other pair preparations with the same weight give the same reading. The weight gives the probability of this colour symmetry in the specified preparation. The checked contraction of the two shared colours gives a return amplitude of one third when the aperture shifts. Its square predicts the two held one-ninth returns. The intervening measurement is on the surviving copies. [Lean contractions](SingletReadout.lean) · [Independent integer-operator and count check](verify.py)

The charge and colour evidence identifies a specific candidate comparison. The established charge/colour classes and their conjugates can be prepared deliberately. Physical spin and generation-sensitive production or daughter records on a common carrier remain open. [Quark channel comparisons](../../../particles/standard_model/QUARKS.md)

Release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. From RER run the following. The optional `--archive` argument to the Python checker names the mounted run directory and checks the six stocks and facing ports against the arrays.

```sh
p=model/candidate_laws/reciprocal_seam/openwave/row_12/rim_singlet
node "$p/measure.mjs" --ldc ../large-defect-collider
python3 -B "$p/verify.py"
(cd Lean && lean -DwarningAsError=true "../$p/SingletReadout.lean")
```
