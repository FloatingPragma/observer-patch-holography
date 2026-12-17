# Two outer predictions fixed before opening the cuts

**2a · 2b.** All 113 initial matches missed both outer predictions on the fitted radii. Even allowing additional nonnegative stress anywhere, no single terminal setting that gave a positive four-radius profile still passes all six. A different radius calibration can change the answer. This tests whether these particular measurements are candidates for a physical conformal ball entropy.

[Plan](PLAN.md) · [Predictions](issued.json) · [Reader](check.py) · [Results](measured.json) · [Independent projection](test_forecast.py)

Start with the [propagating cohort](../propagation/README.md) on v5 Level 202 job 20261216-v5-r13952-02, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. All 29 interior and 84 exterior four-radius matches are included. At 1113 the next two regions add 785 at radius 2.1, then 787 at 2.4. These are withheld projections of the same theoretical position distributions. No independent physical observation is claimed. [`issue.py`](issue.py) used only the two previous responses. The SHA-256 of the forecast file posted in the team log before the test was `43803f94ed5cc15d3973d99d4d28357d419f7db426cc0721ea7f757517a6e417`.

## A compact source makes an extrapolation

For all changes of stress inside $a=1.2$ the flat conformal prediction is $Rs(R)=\pi(R^2 E-M)$ once $R\ge a$, where $M$ is the second radial moment. This holds even for signed changes. Taking $b=1.6$, the predicted derivative for the next two balls is
$$
s(R)=\frac{b s(b)(R^2-a^2)-a s(a)(R^2-b^2)}{R(b^2-a^2)}.
$$

**Observer 0.** The only initial match involving the archive uses the exterior report, pair 346→340, −4 tag, 21 lists or 63 visits at 1118. The detector resolves each exterior home and pools all interior positions. Entries are entropy derivatives in nats per unit change of the transfer probability.

| Fitted radius | Compact prediction | v5 follow-up |
|---:|---:|---:|
| 1.20 | input | 0.235743 |
| 1.60 | input | 0.507355 |
| 2.10 | 0.802552 | 0.493593 |
| 2.40 | 0.967851 | 0.538512 |

The fall from 1.60 to 2.10 excludes any strictly increasing recalibration for this particular profile under a nonnegative conformal increment. Across all settings, 109 responses were below the first extrapolation and four above. All 113 undershot the second. The smallest absolute misses exceed 0.00338102 and 0.00900448 respectively. The [tests](test_forecast.py) differentiate the entropy again from the registered sector's terminal distributions. The interval reader uses 192-bit arithmetic.

## Why positive de Sitter sources also fail at these radii

The flat function $Rs$ must be convex in $R^2$ for every nonnegative radial increment, including extended matter. That same **necessary** test applies to the static de Sitter kernel. For a unit shell at $r$, write $q(R)$ for its [entropy response](../README.md#a-necessary-and-sufficient-test-for-a-positive-radial-source). For $0<r<R$ in the patch, $q,q'\ge0$ and
$$
 q''+k\cot(kR)q'-k^2\csc^2(kR)q=0 .
$$
Consequently
$$
 \frac{d^2(Rq)}{d(R^2)^2}
 =\frac{(1/R-k\cot(kR))q'+(k^2\csc^2(kR)-1/R^2)q}{4R}\ge0.
$$
The derivative jumps upwards where a shell first enters, and the central case follows by continuity. Integration over positive shells preserves convexity. This proves the extension without choosing a curvature radius after looking at the data.

For each of the 113 readings at least one adjacent slope drops. A chord inequality certifies a required absolute correction greater than 0.01416196 nat per unit probability for every such profile. The archive example needs at least 0.09070. The error bound refers to these 113 selected profiles, not to a minimum over all possible detectors. None of the 22 four-radius cases admitting support on the fitted 790–796 segment is even increasing throughout all six cuts.

[Recalibration](../ruler/README.md) can accommodate nine increasing profiles with extended sources and a changed common chart. [Mixing protocols](../pool/README.md) permits a six-cut fit with both interior and exterior data but fails the seventh comparison. Neither construction establishes the physical calibration of a local bulk entropy.
