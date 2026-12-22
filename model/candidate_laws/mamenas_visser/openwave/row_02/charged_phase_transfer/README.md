# Reading a path phase on arriving charged material

Two simulated stations read opposite signs in the arriving mark's circular analyzer for opposite launch phases on all **240 held sphere donors**. The endpoint sector frequencies agree. Reading the initial location before the comparison erases the contrast, as do equal marked orbitals on the two launch paths and ordinary delivery after a fresh comparison. The result establishes a phase-sensitive charged arrival on the declared **retained** comparison. [Design](DESIGN.md) · [Complete original-start counts](records.json.gz)

| Shared readout | Result across both stations |
| --- | ---: |
| Donors with opposite signed Y resolved in both stations | 240 of 240 |
| Smallest simultaneous 99% lower bound on either retained contrast magnitude | 0.0025830 |
| Largest difference of endpoint frequencies between opposite phases | 0.001979 |
| Largest opposite-phase Y difference among the three controls | 0.003304 |
| Largest retained Y discrepancy from the separate calibration point prediction | 0.002663 |

The source is the marked orbital and first listed ring neighbor from each held singleton across levels 12 and 13. Each station supplies a coherent placement whose two alternatives put the mark at opposite endpoints of that seam. One alternative uses the reconstructed orbital. The other uses a separately prepared copy after one fixed maximal-contrast native turn on the same seam. A supplied phase plate sets the relative phase. The observer counts one booked contact, records both endpoint sectors after the common native turn, and corrects the terminal circular score using the retained cross sign. The registered control applies the same fixed native turn to the delivered pair after calibration on independent stocks. It has no cross sign on the delivered pair. The preparation, phase plate, turned receiver frame and access to the actual comparison output are apparatus choices. [Held excerpts and their USB provenance](../../row_11/held_daughter_order/README.md) · [Registered service](../../../SPEC.md#a-booked-seam)

## What the comparison establishes

Let $u,v$ be the two unit marked rays in the input frame and $h$ the common unit clear ray. Prepare the equal coherent superposition of the two port orders with relative phase $φ$. The signed retained comparison applies $(I+sS)/2$, where $S$ exchanges both ports, and the two native endpoint turns preserve sector. In the known turned frame, resolving a mark at either port delivers the ray $u+s e^{iφ}v$, up to a common factor. Let $b$ be the squared length of the component of $v$ perpendicular to $u$. For real $u,v$ at $φ=±π/2$, each joint outcome of terminal port and cross sign has probability one quarter. A circular analyzer in the plane of the two rays gives signed Y mean $s\sqrt{b}\sin \phi$ at either port for either sign. Correcting the sign and summing all starts gives $\sqrt{b}\sin \phi$. The full six-level operation checks this identity for each donor. With a common marked ray, as in the earlier sharp-discovery premise, $b=0$ and the circular read is phase-blind. [Common-orbital result](../recoil_interference/README.md) · [Finite sharp-discovery domain](../../row_30/sector_fringe/README.md)

Separate banks measure $b$, the phase-plate sine and cosine, and known circular outcomes in the turned receiver frame. Each bank keeps all $2^{21}$ seeded original starts. The signed mean radius is 0.003954, rounded upward, using a simultaneous 99% Hoeffding allocation over $2^{16}$ coordinates. The prediction propagates the calibrated $b$ interval through its square root before comparison with the arrival counts. The position theorem continues to apply when the two orbitals differ. The new result concerns terminal polarization at one contact. A propagating mode with physical momentum and energy independently read on the released charge remains the next mass-shell premise. [Open-rail position comparison](../linear_recoil/README.md) · [Finite mass shell](../../../../../../Lean/Geometry/MassShellKinematics.lean)

Read-only replay from RER:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.charged_phase_transfer.measure
```
