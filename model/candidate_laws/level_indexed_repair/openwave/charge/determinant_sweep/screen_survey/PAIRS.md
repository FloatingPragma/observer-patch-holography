# Six real phase comparisons would distinguish winding parity

**Every paired loop brought the grant back to its own launching register in both directions.** The six measured contours pair the pentagons as (0,1), (2,4), (3,6), (5,7), (8,10) and (9,11). On complete Level 1 their lengths in paid contacts are 12, 12, 12, 12, 12 and 14. On Level 2 they are 20, 22, 20, 20, 20 and 20. Both starting registers gave the same result. These paid returns qualify the paths and the common output lane. The phase probabilities below are predictions for an additional interferometer. [Bilateral comparison and exact checks](pair_phase.py) · [Level 1 books](level1.json.gz) · [Level 2 books](level2.json.gz)

### What would be measured

Use a reciprocal phase comparison around each paid contour relative to a coherent bypass. Require that the measured channel composes as a common sixth-root phase around the screen, that each hexagon is flat in that channel and that each pentagon carries either +1 or −1 sixth of a turn. The ordinary lane switch gives only the cube of the proposed link phase. For example, a pentagon's allowed residue 3 would give the same switch. Excluding that half-turn and identifying the matter channel both require independent calibration. Retained records of the arm, altered reference timing or insufficient visibility can invalidate the test.

Let $B>D$ be the measured bright and dark standards on the same apparatus, using phase 0 and a calibrated additional phase of π. For reversals of a contour require matching pickup, gain and background. In the usual linear interference response $a+c\cos(\delta+\phi)$, averaging the measurements at $+\phi$ and $-\phi$ cancels the unknown sine quadrature. The direction-average then equals $(B+D)/2+(B-D)\cos\phi/2$. This matching or an independent zero-phase calibration matters: the two bypass standards alone cannot fix an unknown sine response in one orientation.

| Two enclosed pentagons | Relative phase to the bypass | Normalized average $(P-D)/(B-D)$ |
|---|---:|---:|
| Equal signs | +2π/3 or −2π/3 | 1/4 |
| Opposite signs | 0 | 1 |

Use the midpoint **5/8**. In raw probabilities it is $(5B+3D)/8$. A guaranteed positive contrast $V=B-D$ leaves a margin $3V/8$ on either side. If the direction-average has maximum absolute error $e$ and **each** reference has maximum error $b$, then $e+b<3V/8$ suffices. Use a certified lower bound on $V$, and simultaneous error bounds if drawing the six conclusions together. Equal errors $e=b$ must be below $3V/16$ for this worst-case guarantee. The reader exhibits two distinct instruments at equality with identical three reported numbers. Reference matching on the actual signal and visibility in the presence of its arm records remain physical premises.

### Why the six answers determine parity

Write $k$ for the number of negative pentagons in the common orientation. Each reciprocal edge cancels in the product over all faces, so the total principal residue $12-2k$ is a multiple of six and $k$ is a multiple of three. The winding number is $W=2-k/3$. An opposite-sign pair contributes one negative pentagon; an equal-sign pair contributes zero or two. Hence **the parity of the number of opposite-sign pairs equals the parity of $W$**. Simultaneously reversing the orientation changes the sign of $W$ and preserves the test. This determines parity even when the measurements cannot orient one pentagon's sign.

Five pair tests can miss an odd winding. For example, omit (9,11). Begin with twelve positive signs. Reverse 0, 1 and 9: the first five normalized real readings are still all 1/4, but (9,11) moves from 1/4 to 1 and the winding changes from two to one. The reader realizes the change using reciprocal link phases on **each actual mesh**, leaving the native lane unchanged on every payment. It supplies an analogous control for any one omitted pair.

Six is also worst-case optimal among comparisons of individual pairs with this real readout. If five chosen pairs leave three corners untouched, change their three signs. If they leave just two untouched, the five pairs must be disjoint; change one entire observed pair and one untouched corner. Both cases keep the all-equal readings on the five queries, including queries chosen adaptively on that reading. For these particular six registered pairs a favourable set of five answers can suffice. If four or five of those five are opposite, even winding is forced. With zero through three opposite, either parity remains possible. The reader checks all 1,366 sign assignments compatible with whole-sphere closure.

The result concerns the specified sixth-root channel and its admissible lift. A nonflat intervening hexagon could also change the fringe on an archived pair contour. Allowing arbitrary smooth phases or arbitrary unobserved full turns requires a separate continuity and unwrapping premise. A change on these tests would then need its own interpretation. Run `python3 -IBS pair_phase.py` for the records, controls and threshold.
