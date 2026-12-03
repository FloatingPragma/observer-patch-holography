# Identifying the excitation after free release

**Reciprocal Seam preserves a localized weak singlet through the primary release.** The Level 202 sign records give a probability bound for recognizing that specific mode, even if the local meters can read stocks outside the weak sector. The proof takes Reciprocal Seam's quiet repair rule as given. An exact control shows which observer records distinguish that rule from another consistent repair. Row 4 remains open for submission. [Published criterion](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md#L104) · [Standing review](REVIEW.md) · [Receipt](release-certificate.json)

## The measurement identifies the same singlet

At a strict double–vacancy comparison, the two repair orientations give the same rank-one weak singlet projector $S$ on the two endpoints after the collar is traced out. Every subsequent primary contact at either endpoint takes the quiet branch. Its complete material operation is the identity there, including on correlations with an untouched reference. The two owners can therefore detect that same mode on separate preparations after the documented free contacts. Each local analyzer reports a weak sign or an outside-weak outcome. An observer compares the two signs on each of three aligned axes. Neither local sign distribution distinguishes an intact singlet from the controls. [Source and free evolution](WeakRelease.lean) · [Local meter and replica protocol](FREE_READOUT.md#an-unreserved-local-measurement)

Let $A_x,A_y,A_z$ be the three opposite-sign effects on the full two-port space and let $P$ be the joint weak-sector projector. The actual detector matrices obey

$$
A_x+A_y+A_z=P+2S.
$$

Each equals $(P-\sigma_i\otimes\sigma_i)/2$ with the Pauli operators extended by zero outside their weak sector. The identity shows exactly what the three observer comparisons determine. The singlet detector would accept with probability $F=(p_x+p_y+p_z-w)/2$, where $w$ is the probability that both meters read weak on any of the three settings. Using $w\leq1$ gives a lower bound that includes every outside-weak and equal-sign result. A relative phase reversal has the same one-site marginals and the same perfect $Z$ anticorrelation, but removes the singlet signature. [Matrix replay](release_certificate.py) · [Finite implication](ReleaseCertificate.lean)

| Matched preparation or law | Opposite signs on $X,Y,Z$ | Joint weak probability | Singlet probability |
| --- | --- | ---: | ---: |
| Ordinary repair after its strict birth | 1, 1, 1 | 1 | 1 |
| Relative phase reversed | 0, 0, 1 | 1 | 0 |
| Quiet weak-pair randomization | ½, ½, ½ | 1 | ¼ |

All 21 enclosed Level 202 pairs with two later ordinary contacts per endpoint gave opposite signs in all 8,064 reads. Under the fixed-preparation and calibrated meter model, this certifies **at least 0.970414 singlet probability for each of the 21 pairs at simultaneous 99% confidence**. For one pair, the probability of all opposite signs on 128 independent repetitions per axis is $(p_xp_yp_z)^{128}$. The arithmetic–geometric mean inequality bounds it by $((1+2F)/3)^{384}$. Invert this event with error $0.01/21$ per pair. The simultaneous bound requires no independence between pairs on the same copy. These are added detector readings on matched simulated preparations authenticated by the original Level 202 sharp receipts. No physical clock units, measured binding energy or electron assignment enter this inference. [Level 202 meter data](core-meter.json)

## What can the repair records distinguish?

The August common-origin construction already used idempotent local repair, and the later intercell design checked revalidation of settled records. Idempotence on the declared repair records does not identify the complete ordered material channel. Even idempotence of the entire channel is insufficient by itself. [Dated common-origin construction](https://github.com/FloatingPragma/observer-patch-holography/commit/df5c9acc3) · [Intercell revalidation](../../../../experiments/joined_seam/SAME_SOURCE_EPOCH.md)

After the quiet guard and ordinary restoration, apply the same alternative local channel to each of the two contacting ports. Write $P_w$ for the one-port weak projector.

$$
D(\rho)=(I-P_w)\rho(I-P_w)+\operatorname{tr}(P_w\rho)P_w/2.
$$

It leaves every ordered sharp-load probability and all earlier collar and ballot records unchanged. Its Kraus operators act on the contacted material only. The map is idempotent and covariant under the registered block-preserving gauge action, since it is the identity on the complement and replaces the weak block with its normalized identity. At the first subsequent quiet encounter of either original endpoint, the other original endpoint can remain untouched. The original pair's one-site statistics are unchanged, while the joint singlet probability drops from 1 to ¼. This supplies an alternative even if the quiet-swap control is excluded for failing repeatability.

If a quiet service is idempotent on the **complete material channel** and recoverable on that same domain with its available outputs, it is the identity. Apply injectivity to $R(R(\rho))=R(\rho)$. The specified native write, copy and undo realizes this channel. The independent reference meter distinguishes it from exchange or block readout. A dilation with a hidden discard does not give the observer a recovery map. This characterization explains what the observed channel preserves. It adds no premise to the stability proof under the specified law. [Proof](ReleaseCertificate.lean) · [Reference meter](address_reference/README.md)

## Scope of the result

The observed persistence is a charged-code weak singlet at its forming pair of addresses under the native primary contact rule. The signature uses both original halves, survives the available contact window and excludes an uncorrelated or phase-reversed pair with the same sharp preparation. The release experiments distinguish this from both a site occupancy record and a detached correlation between distant addresses. Two exterior stations can detect it during a staged contact with the added tap. Their completed untouched services cannot. The link to an effective particle remains open. [Exterior tap and matched tests](FREE_READOUT.md)

OpenWave separately reviews whether a design choice that affects the result was selected to obtain persistence. The original registration and the later intercell design document quiet restoration as part of the contrast read and revalidation. This gives a design rationale to assess at filing. The same work also discusses pair persistence, so the earlier full-credit review left the choice's provenance open. The official criterion does not require a derivation of the law. A dated independent design reason can meet the filing test. [First law registration](https://github.com/FloatingPragma/observer-patch-holography/commit/df6f9356ac17a335f8bb100c82e6e9683d2ac4f0) · [Original design](../../../../experiments/joined_seam/SAME_SOURCE_EPOCH.md) · [OpenWave filing gate](../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#row-4)

The prepared frequency-3 compact mode gives a different all-time persistence result on the uniform exchange apparatus. Its detector has exactly zero probability on untreated native gateway births and remains dark throughout every exposure of that exchange. Its controlled inward swap and local selection are part of that preparation. Its all-time theorem therefore applies to the prepared chamber mode. [Compact mode and native source audit](../row_02/compact_selection/README.md)

From RER, replay the certificate, the original simulated meter and the finite implications.

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.release_certificate --verify
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.core_meter LEVEL202_MATERIAL --verify
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_04/ReleaseCertificate.lean
```
