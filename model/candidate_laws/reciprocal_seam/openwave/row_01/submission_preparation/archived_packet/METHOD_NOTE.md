# Method note · Row 1 · Charge quantization on Reciprocal Seam

**Local grade Partial. Filing verdict HOLD.** No mark is requested. [Design](DESIGN.md) · [Clauses](CLAUSES.md) · [Controls](CONTROLS.md) · [Choice ledger](PREMISES.md)

## Equations

**Local update.** Each seam $(a,b)$ carries an oriented electric reading $E(a,b)=-E(b,a)$ in units of $e/3$. The two endpoint observers read it with opposite signs. The declared charge table gives each stock a calibrated reading $Q$ in thirds: $(0,1,1,1,0,-3,-3)$ on (vacancy, three colours, weak upper, weak lower, double). A strict write or a booked full exchange between $a$ and $b$ updates matter and seam in the same term:

$$
E'(a,b)=E(a,b)+g\left(Q'(a)-Q(a)\right),\qquad Q'(a)-Q(a)=Q(b)-Q'(b),\qquad g=1 .
$$

A completed quiet service carries no current. The declared face step, with oriented face boundary $C$ and step $h=1/3$, is

$$
B'=B-hC^{T}E,\qquad E'=E+hCB',\qquad DC=0 .
$$

**The owners' own comparison.** Each owner $v$ compares its outward seam sum with its own calibrated charge reading:

$$
G(v)=(DE)(v)-\rho(v),\qquad (DE)(v)=\sum_{w}E(v,w).
$$

At $g=1$ every term of the strict write, the booked full exchange, the quiet service and the face step leaves $G(v)$ unchanged. The balanced preparation starts at $G\equiv0$.

**The observers' instrument.** A rim observer of region $R$ holds the reciprocal readings of every enrolled seam that leaves $R$ and sums them:

$$
\Phi_R=\sum_{e\in\partial R}s_{R,e}E_e,\qquad \text{reading in } e = \Phi_R/3 .
$$

Interior seams cancel in pairs. With $G\equiv0$ the rim reading equals the enclosed charge, $\Phi_R=\sum_{v\in R}\rho(v)$, and a deformation of the rim across neutral owners or a face circulation leaves it unchanged.

**The observable.** Two observers on disjoint rims, one around the birth and one around the distant stop, read the same release copy at the same stop. Their joint law $P(x,y)$ gives

$$
m_1=\mathbb{E}[x],\quad m_2=\mathbb{E}[x^2],\quad c=\mathbb{E}[xy].
$$

One whole unit at one of two places gives $m_1=-1/2$, $m_2=1/2$, $c=0$. Two sharp halves give $m_1=-1/2$, $m_2=1/4$, $c=1/4$. Equal means do not separate the two cases. The joint reading does.

**What the integer turns on.** In the family $Q_t=Q+tN$, with $N$ the load, a current changes by $t\Delta N$. An equal-load loop and the relative strict-branch spacing are blind to $t$. Pure hypercharge $Q=Y$ gives the two birth cuts $(-1/2,-1/2)$ with probability one, under the same Gauss balance and the same cut deformation invariance.

## Terms and code

Paths are relative to the repository root. Lean line numbers were read in this worktree.

| Term | Code or proof |
| --- | --- |
| Charge table $Q$ | `model/candidate_laws/reciprocal_seam/electric.py`, `CHARGE_THIRDS` (line 15) |
| Strict write with its seam term | `electric.py`, `repair_terms`, `flux_after`, `ElectricField.apply_term` |
| Booked full exchange | `electric.py`, `swap_term` |
| Face step $h=1/3$ | `electric.py`, `ElectricField.step` |
| $DE$ and $G$ | `electric.py`, `ElectricField.divergence`; checked at every capture in `openwave/row_01/spatial_charge_source.py`, `capture` |
| Balanced preparation, three colour references, vacant spectators | `spatial_charge_source.py`, `balanced_preparation`, `release`, `source_runs` |
| Level 202 camera, strict births | `spatial_charge_source.py`, `source_camera` on `openwave/row_04/phase-aperture.json` |
| Rims, booked route, rim reading | `openwave/row_01/enclosing_stations.py`, `enclosure`, `reports` |
| Far receiver contour | `openwave/row_01/spatial_charge_periods.py`, `ScreenDual.measurable_region`, `contours`, `period` |
| Half-current changed booking | `enclosing_stations.py`, `half_current` |
| Rim distance and ambiguity witness | `enclosing_stations.py`, `fault_limit`, `decode` |
| Gain sweep $g\in\lbrace1,1/2,0,2\rbrace$ on Level 1 | `openwave/premises/choice_ledgers/gain_sweep_rer.py`, `gain_apply`, `sphere` |
| $G$ preserved by each term and every prefix | [`ChargeSector.lean`](../../model/candidate_laws/reciprocal_seam/openwave/row_01/ChargeSector.lean#L35) `gaussResidual_step`, `gaussResidual_prefix` (line 45) |
| Rim reading equals enclosed charge; no sharp half on a calibrated prefix | `ChargeSector.lean` `balanced_cut_eq_charge` (line 71), `calibrated_prefix_excludes_half` (line 92), `disjoint_cuts_one_marker` (line 117) |
| Face step preserves $DE$ | [`SeamField.lean`](../../model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean#L8) `preserves_budget` |
| Rim deformation | [`ClosedCut.lean`](../../model/candidate_laws/reciprocal_seam/openwave/row_01/closed_cut/ClosedCut.lean#L51) `deformation` |
| Only $g=1$ keeps every owner's $G$ and every cut equal to its enclosed charge | [`SeamGain.lean`](../../model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/SeamGain.lean#L92) `gauss_write`, `all_owners_preserved_iff` (line 134), `cuts_agree_iff` (line 243) |
| Offset $t$: blindness and what fixes it | [`ChargeAttachment.lean`](../../model/candidate_laws/reciprocal_seam/openwave/row_01/topology_closeout/ChargeAttachment.lean#L25) `transfer_offset`, `equal_load_transfer_blind` (line 30), `strict_branch_spacing_blind` (line 36), `cross_load_agreement_forces_zero` (line 43), `topology_and_gauss_allow_half_split` (line 62), `neutral_preparation_fixes_offset` (line 73) |

## Results beside their gates

All values are exact rationals. The headline script recomputes each from [data/](data/). Run `python3 -I -B openwave/1/headline.py` from the repository root.

| Gate | Result | Receipt |
| --- | --- | --- |
| Native joint law on two disjoint rims, rank 49 and rank 5 | $(-1,0)$ and $(0,-1)$, weight $1/2$ each; $m_1=-1/2$, $m_2=1/2$, $c=0$ on both releases | [enclosing-stations.json](data/enclosing-stations.json) |
| Same reader, half the exchange current on the same charged branch | $(-1/2,-1/2)$ with probability one; $m_2=1/4$, $c=1/4$; residuals $G=-1/2$ and $+1/2$ at the two route ends | same |
| Disjoint rims around the birth | 9 at rank 49, 7 at rank 5: up to 4 and 3 wrong seam reports, or 8 and 6 erasures, are corrected | same |
| Gain $g=1$ on the complete Level 1 sphere, three strict births | receivers $(-1,0)$ or $(0,-1)$, $1/2$ each; every cut equals its enclosed charge; no owner with $G\ne0$ | [gain-sweep-rer.json](data/gain-sweep-rer.json) |
| Gain $g=1/2$ | $(-1,0)$ or $(-1/2,-1/2)$, $1/2$ each; Gauss residuals $\pm1/2$ | same |
| Gains $g=0$ and $g=2$ | whole units, $(-1,0)$ with probability one, or $(-1,0)$ and $(1,-2)$; cut differs from enclosed charge on one branch; Gauss residuals $\pm1$ | same |
| Charge table $Q$, $Y$, $Q+(e/2)N$ on the same history | birth cuts $(-1,0)/(0,-1)$, $(-1/2,-1/2)$, $(-1/2,1/2)/(1/2,-1/2)$; cross moments $0$, $1/4$, $-1/4$; identical collar record | [topology-closeout.json](data/topology-closeout.json) |
| Spatial periods, 590 independent cycles per camera | every release period is a whole unit; a visible colour stock gives generator $1/3$ on the whole camera and generator 1 near the unit | [spatial-degree.json](data/spatial-degree.json) |
| Catalogue rank-1 booking, raw signed seam words | source cuts $(-3,-3)$ then receiver cuts $(-3,-3)$ in $e/3$; complementary herald zero; half-flux reference $-3/2$ on all four cuts | [lepton-cut.json](data/lepton-cut.json) |
| Completed primary service, 49 inputs | endpoint changes $-e$, $0$, $+e$ only; a quiet-swap law moves thirds on 12 inputs | [primary-charge-transport.json](data/primary-charge-transport.json) |
| Changed four-site interaction | native regional excess $(-3,0,0,0)$, changed $(0,-1,-1,-1)$ in $e/3$ | [fragmentation.json](data/fragmentation.json) |

The rank-49 and rank-5 joint laws, the half-current readings and the rim counts are read back from the stored summary of `enclosing-stations.json`. That receipt does not hold the seam words behind each rim. The research replay `python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.enclosing_stations --verify` rebuilds them from the committed camera and the registered operations and compares the whole receipt.

**Scope**: Exact observer comparisons on balanced finite preparations of Reciprocal Seam with release `20261203-electric-seams-v1`: the native strict write at two archived Level 202 births (ranks 49 and 5 of the radius-24 aperture of run `level202-r7904`), a prescribed booked route of full exchanges, completed quiet services and 0, 1 and 3 declared face steps; the three strict births of the complete Level 1 sphere for the gain sweep; the declared charge table and seam rule; three supplied colour references outside both read regions; vacant spectators. The integer unit is a property of the declared table at gain one. Its zero per unit of load and its attachment to a native topological sector are not computed. Driven terminal operations, native spectator charges on the Level 202 routes, other births of the aperture and arbitrary release are outside this calculation.

## What was not computed

- No native topological selector: the field of the declared construction has real seam and face values, and no compact seam character is defined on it ([topology closeout](../../model/candidate_laws/reciprocal_seam/openwave/row_01/topology_closeout/README.md)).
- No absolute charge reading across unequal loads with a reference fixed independently of the table, so $t=0$ is not measured.
- No prospective run: every result here was known before this package was written.
- The Lean modules were not rechecked for this package. Their commands are in [RECEIPT.json](RECEIPT.json).
- The rim experiment ran on two of the 37 authenticated strict births of the aperture.

## Classification of every piece

| Piece | Kind |
| --- | --- |
| Camera addresses, enrollment, the archived strict outcomes at the two births | native record of release `20261203-electric-seams-v1` |
| Electric seam rule, charge table, face chart and step $h=1/3$ | declared construction |
| Three colour references, the balanced initial field, vacant spectators, the booked route | supplied preparation, built from registered operations |
| Rim sums, the far receiver contour, the half-current booking, the half-flux reference | commissioned apparatus |
