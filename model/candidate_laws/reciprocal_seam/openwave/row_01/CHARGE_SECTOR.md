# Why a released unit stays whole under native repair

The two endpoints compare their signed flux and charge through the same service. The difference between each observer's outward flux sum and their calibrated charge cannot change. A split into two sharp half readings would require a nonzero residual in each of two separated regions. The Level 202 replay and the finite proof establish this exclusion on the registered charge-preserving release domain. [Signed records](charge-sector.json) · [Executable](charge_sector.py) · [Lean proof](ChargeSector.lean)

## The invariant the observers can check

Write $D E(v)$ for the sum of the electric records directed out of $v$, and $\rho(v)$ for its independently calibrated charge reading, both in units of $e/3$. Define the residual $G(v)=D E(v)-\rho(v)$. In every term of a strict write or full swap, the change in either endpoint's outward electric reading equals the change in its material charge. A quiet return changes neither. A face update adds a circulation whose contributions cancel at each vertex. Thus $G(v)$ stays equal to its initial reading at every step. This argument applies to each nonzero transition, so a coherent combination of branches stays in the same sector. [Adopted rule](../../SPEC.md#electric-seams) · [Gauss and face update](seam_field/SeamField.lean)

A calibrated release starts with $G=0$. On any enclosing cut, internal seams cancel in the signed sum. The remaining sum equals the sum of the enclosed integer readings in units of $e/3$. A sharp half unit would give $\pm3/2$ in those units, which is absent in that sector. This explains why the broader field can support an imposed half-flux pattern and still exclude it as an outcome of this release. It is the locally conserved balance that separates the two initial preparations. Individual links may have fractional readings in units of $e/3$ even in the matched sector.

The released charge has a stronger property in the one-unit preparation. A strict write converts the charged double into one lower weak stock and one neutral upper stock. The exact table of all 49 ordered inputs preserves the count of charged doubles plus lower weak stocks in every nonzero branch. Swaps move whole stocks, and curl leaves the stocks in place. Charge transport can therefore change which boundary contains the unit. Two disjoint boundaries missing the compensators can read $(-e,0)$, $(0,-e)$, or $(0,0)$ if the charge is elsewhere. Equal marginal means of $-e/2$ can arise by comparing different stops while each joint record still places the whole charge on one side.

## The same difference survives coloured spectators

Both native outputs of one strict birth are available as matched comparisons. In one, the active stock reads $-e$ while its original partner reads zero. In the other, the readings are reversed. Keep all other preparations matched, including coloured stocks. The two differing sites are both load one. Quiet operations preserve the labels there. Strict double–vacancy operations on bystanders have the same collar outcomes and amplitudes in both preparations. Full swaps carry the two differences as whole markers. Face steps leave the charge differences fixed.

Thus on every common undriven word the difference in the charge enclosed by a region is
$-e\,\boldsymbol{1}_{\mathrm{active}\in R}+e\,\boldsymbol{1}_{\mathrm{partner}\in R}$.
On matched Gauss records, this is also the difference of the two enclosing electric readouts. A cut may deform while it avoids the two marked endpoints. Closed face circulations change individual seam records and preserve this signed cut value. Two disjoint cuts that leave out the partner cannot each carry part of the negative unit. An exhaustive five-site comparison with a mobile colour spectator, a double and a vacancy checked **240 paired words, 5,160 matched operator branches, and 19,440 disjoint cut comparisons**. This uses the same matter spectrum as the comparison that allows distinct thirds when the interaction is changed. [Same-spectrum comparison](fragmentation/README.md)

## Read the two Gauss sectors on the same Level 202 chart

We used the authenticated birth at **1597173463–1597173462** and the existing six-swap route. We added a half-third of outward flux to each oriented edge of one closed loop. This supplies fractional link values on the same matter preparation without changing the calibrated local balance. A native face update follows each booked crossing. The three cut readings are $(-e,-e,0)$ at the inside stop and $(0,0,-e)$ at the outside stop. The local residual stays zero throughout.

For the comparison arm, supply the half-flux pair on the same chart while leaving the stock and compensators fixed. The two stops then have residuals of $-3/2$ and $+3/2$ in units of $e/3$. The enclosing measurements read two sharp $-e/2$ values and retain them through four face updates. Those joint readings are distinguishable from the balanced release, and the preserved residual prevents any sequence of the tested operations from taking one preparation to the other. [Earlier independent half-flux detector calibration](FIELD_HALF_CONTROL.md) · [Raw records on the authenticated chart](charge-sector.json)

This proves the no-half-split result for the specified release operations and separates it from the question of which charge classes arbitrary driven instruments can access. A broader result needs the driven instruments' own current accounting and an independently verified relation for any extra released degrees of freedom. [OpenWave review criterion](https://github.com/openwave-labs/openwave/blob/main/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md#5-the-three-rows)

## Replay

From the RER root, in the project Python environment:

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.charge_sector
```

Add `--material /path/to/l202` to reauthenticate the source and wiring from the original tables. From `Lean/`:

```sh
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_01/ChargeSector.lean
```
