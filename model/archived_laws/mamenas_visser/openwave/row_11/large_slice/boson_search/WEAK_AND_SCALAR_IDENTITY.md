# Weak signs and neutral clock lines on the native cut

The first shared booking at each of **3,666 marked-peer singleton gateways** can distinguish a calibrated weak-ladder intervention from ordinary service. Its two endpoint readers and its sign bank cannot distinguish the two ladder signs. A separate search used **480,000 original comparison signs and 96,000 terminal bits** on the central observer and three neighboring clocks. None of the four clocks carried a resolved held line in the tested pair scalar or the independently measured port dipole. These outcomes constrain two candidate instruments on the 10M run. They give no native W, Z or Higgs species assignment. [Weak-sign receipt](weak-gateway-sign.json) · [Held line receipt](neutral-pair-lines.json)

## Can the next shared encounter carry the sign of a weak transition?

Use the first two nonparallel posted turns on the center's marked port to orient the prepared triplet ladder. At each enrolled gateway apply either signed ladder immediately before its first shared comparison, retaining failures. The peer starts in its original real marked orbital. Calculate the distribution of 81 outcomes per original start. There are nine possible negative counts in the shared eight-shot bank, three donor hit counts on its two terminal readers, and three peer hit counts on its two terminal readers.

At row 6,396,870 port 8 and row 6,396,871 port 10 the *actual* first bank gave two negatives, one donor hit and zero peer hits. This bin has probability **0.098038** under either intervention and **0.126286** under ordinary service. Over all 3,666 enrolled gateways the largest total variation between the two intervention laws is zero. Total variation from ordinary service ranges from **0.15324 to 0.98403**, with mean **0.63845**. The sign degeneracy survives a detector with substantial sensitivity to the intervention.

For a real source, the two granted orbitals are complex conjugate up to an overall sign, and the two refusal orbitals are conjugate. The real peer measures the squared magnitude of its inner product with each. Every shared count therefore has the same probability for both signs. Conditioned on that count, the peer undergoes the same real rotation and has identical subsequent local readout under either intervention. The donor's real-axis terminal effect also has equal probabilities. A circular analyzer *at the donor*, transported with the observed turn and joined to the granted branch, gives mean acceptance **0.27305** for one sign and zero for the other per original start. This calculation verifies a sign-sensitive source control and explains why the native receiving instrument loses that distinction. A physical W identification would require the signed electric step and a massive vector on a source-linked native transition. [Executable](weak_gateway_sign.py) · [Charged-current dictionary](../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [Enrolled shared bookings](../lepton_search/SINGLETON_ROLES.md)

## Does the native rotational scalar carry a persistent clock line?

The pair scalar here comes from the signed same-sector SWAP bookings. For the real product orbitals on the archived law its trace weight is $(1-2p_-)/3$, where $p_-$ is the measured minus probability. The antisymmetric internal triplet weight is $p_-$. Upon subtracting their means, the two series are exactly proportional. Looking for peaks in both projections of the same signs supplies one independent time series. A separate directional meter weights the twelve original terminal port bits by a signed coordinate of the port chart. This tests a geometric dipole in the observer records. Identifying it as a propagating physical vector would require a calibrated response to that field. [Exact finite pair-scalar identity](NativeScalar.lean) · [Original four-owner records](../../../row_22/archive_colour_families/README.md)

Use each owner's reference visits at the **start** of each sweep. On sweeps 1–500 fit a constant plus a sinusoidal displacement from the first-half mean over 197 frequencies (4–200 cycles across the training interval). Choose the largest reduction in training mean squared error. Freeze the frequency, amplitude and phase. Use alternating shots of each shared bank as two disjoint scalar streams and the two actual terminal readers as the dipole streams. Choose the best dipole coordinate on the first reader in the training half. Test both its own line and a separately fitted dipole response at the scalar's training frequency. The latter is a check on a proposed common signal in these instruments. Electroweak theory does not require separate physical Higgs and Z particles to have the same frequency.

| Reported row | Scalar training cycles | Dipole training cycles | Resolved held improvement on either proposed meter |
| ---: | ---: | ---: | --- |
| 7,940,505 (center) | 87 | 85 | None |
| 7,940,493 | 173 | 114 | None |
| 7,940,500 | 160 | 53 | None |
| 7,940,506 | 36 | 106 | None |

For each stream the held score is the decrease in mean squared prediction error compared with the frozen mean. On the center's two scalar streams it is **−0.00003486 and −0.00003169**, each with simultaneous 99% error bounded by **0.0000990**. On each clock, an injected 24-cycle reference is recovered and a constant control fails. For every held shot the coefficient of its noise is known before that sweep from the frozen fit and prior clock readings. The conditional Hoeffding bound uses the training amplitude, individual signed shot weights and a union bound over 24 held scores. This controls shot noise on the realized adaptive paths. The frequency range and two-window test do not exhaust transient waves, broader resonances or propagation on a different support. A Z or Higgs claim would need an identified native weak vertex or radial scalar coupling, respectively, with the appropriate pole on the same source. [Executable](neutral_pair_lines.py) · [Electroweak mass and radial-mode hypotheses](../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

## Replay

From the RER root, run the two bounded checks against the deposited observer excerpts and singleton enrollment.

~~~sh
pkg=model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$pkg.weak_gateway_sign"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m "$pkg.neutral_pair_lines"
~~~
