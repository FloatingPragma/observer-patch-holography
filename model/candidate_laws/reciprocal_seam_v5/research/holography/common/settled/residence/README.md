# A natural charged probe and an exact ambiguity in its average residence

**2a · Measured comparison.** One archived opening supplies the negative probe. On fresh matched releases, an observer monitoring the AB field can recover the neutral side from three positive-survival frequencies. Even perfect knowledge of the first frequency and the entire mean residence misses that side.

**2b · Consequence.** A geometry that uses only these two averages to recover both area and volume cannot satisfy fixed-volume stationarity on all the allowed redistributions. The longer readings furnish a source detector. Its calibration to a transverse distance remains open.

[Plan](PLAN.md) · [Native generator](occupation.py) · [Independent interval certificate](certificate.py) · [Readings](dwell.json) · [Tests](test_occupation.py)

## Five named participants

Use [roster 204](../transverse/forks.csv) on job `20261216-v5-r13952-02`, Level 202 shot 0, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [World extract](../../../../../openwave/world/fork_archive.json) has SHA-256 `2a7033d23414c6e20a49725a88e9a030f0a3c5ca0f375ea455b78160bf5fef8c`. With offset 1600534000 take A=730, B=777, C=731, D=782, E=733. [Both ends of each offer](../../../../../openwave/world/fork_audit.md) place EA, AB, BD, AC in that order. A double at E and vacancy at A meet. Their blank electric result gives 5 at E and 4 at A. B, D and C are empty at entry to their respective internal contacts. D received the single in the archived shot. The guard has probability $1/2$ on fresh matched copies. Conditional on it the single finishes at each of A,B,C,D with probability $1/4$. These probabilities come from the primary rule. A positive probe 1 at E is a separate control.

## What is counted?

After the primary reading, isolate the five-home tree, keeping the signed field and the [pilot protocol](../pilot/README.md). Keep the first E answer. At the second AB encounter read whether the charge lies in BD from the signed AB flux. Keep asking at successive AB encounters until the first absence. Count consecutive positive answers starting with the designated one. Charge location uses the flux on this tree. No hidden path or global timestamp is read.

Write $f,g,h$ for EA, AB and the disjoint AC,BD layer. Let $P$ project onto the inside answer. Starting just after a positive AB reading the survivor operator is $K=P g f h P$. Let $w$ collect the amplitudes after the first monitored AB answer, keeping alternative E answers separate. Measure
$$
 J=\|w\|^2,\quad H=\|Kw\|^2,\quad L=\|K^2w\|^2,\qquad
 V=\sum_{j\ge0}\|K^jw\|^2,\quad T=V/J .
$$
Here $V$ counts visits per attempt, including failures, and $T$ counts visits per hit. Both are in AB clock readings. The names carry no assumption of volume or proper time.

* **After** includes pilots already inside before the gate. For the negative charge $J$ falls from 0.40386233 at A,C to 0.37366465 at B and 0.35962257 at D. Under equal conditional splits both $J$ and $V$ decrease as $x=\Pr(B,D)$ rises. Thus $JT$ fails the proposed constancy at equal volume with a constant conversion of flux and duration.
* **Entry** retains only trials recorded outside immediately before the gate, preserving the original per-attempt denominator. Here $J=0.1561933209479$ to the displayed precision at all four positions. The conditional durations are 3.91738, 4.08314, 3.90791 and 4.10124 in A,B,C,D order. **Present** records the complementary incoming answer. Monitoring the incoming side changes interference, so the sum of these two experiments need not give the unmarked result.

## A family invisible to two optimal averages

On the four preparations let $X=(0,1,0,1)$. On the unmarked incoming side solve the exact system
$$
 [\mathbf1,J,V,X]^{\mathsf T} z=(0,0,0,1)^{\mathsf T}
$$
with the four listed vectors as rows after transposition. For the negative pilot $z$ is approximately $(0.489941,3.150514,-1.489941,-2.150514)$. Both charges have a nonsingular respective system with $\max|z_i|<4$. Along $p_i=1/4+t z_i$, $|t|\le0.05$, both $J$ and $V$ and hence $T$ stay constant. The [primary entropy](../firstlaw/README.md) has derivative $\ln2$ in $t$ at zero. No nonlinear reading of just these two averages can supply the changing fixed-volume area on this family.

The negative pilot gives $H'=-0.0002074862$, $L'=0.0034768591$. The matrix with rows $\mathbf1,J,H,L$ has determinant about $1.205913\times10^{-7}$. Its inverse recovers $X$ and all preparation weights. The [saved coefficients](dwell.json) amplify noise, so identifiability does not imply accurate recovery at modest trial counts. Bound a weighted estimate's absolute error by the sum of absolute coefficients times their respective probability errors. The [World team's independent comparison](../../../../../openwave/world/FORK.md) uses first destination and arrival instead of residence.

**Numerical checks.** The certificate builds all 20 words independently at 320-bit precision. Repeated doubling forms the sum of the first 512 operator squares. With $e=\|K^{512}\|_F^2$, contraction bounds the remaining norm by $512e/(1-e)<10^{-38}$. An independent discrete Lyapunov solve checks the totals. The strict inequalities use interval enclosures. Displayed data are rounded. [Replay](../README.md#replay).
