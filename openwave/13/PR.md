# OW-13 · What does it cost to separate three groups?

**HOLD · Independent scientific assessment Partial on Reciprocal Seam · Expected OpenWave mark ⚠️.** The [official M10 cell](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#oph-m10) is 🚧 on Interval Echo at `09f062f7`. This draft requests no award or change of pin. [Exchange audit](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/contrast_floor/AUDIT.md) · [Breakup audit](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/unconditional_breakup/AUDIT.md) · [Review of the package](REVIEW.md)

The [static test for proton and neutron binding](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#simplest-test-per-criterion) asks for “a stable three-quark composite”. On each of two preparations at nine stations, observers can tell whether separation preserves the exchange signal that identifies three groups. **Retaining the signal costs extra field work in both preparations.** Reading every charge erases that signal. A controller can then separate all 81 positive records and 70 of 81 neutral records without raising the field work above its launch value. The [illustrated Atlas page](https://floatingpragma.ai/experiments/reciprocal-seam-row-13.html) follows both comparisons.

## The records

On the complete Level 1 sphere, stations (6, 20, 9), (10, 11, 36) and (37, 39, 78) form the neutral preparation, with probe 7. For the positive preparation, 7 and 9 switch roles. Neighbours compare opposite outward readings on their common contact. In thirds of a calibrated unit, two colour readings and one weak reading give each triple a sum of +2 or −1. One positive triple gives total zero, two give +1 unit. The exterior probe balances the total. The [joint selection](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/uniform_source/README.md) succeeds with probability 1/108 per chosen probe outcome on prepared tips with admitted contacts.

Each observer counts continuing field comparisons on their own record. At equal counts, one set of fresh copies gives mean field work above the common vacuum before the detector acts. On matched copies a pointer compares an idle arm and a whole exchange. Both advance through ten more field comparisons. The exchange arm also applies the difference of the two launch corrections. Observers combine the two pointer phases for each output word by taking the length of the pair of signed probability differences. Adding the eligible lengths gives the exchange score $S$. Invalid words score zero and contribute to the work. The groups are fixed before reading the terminal charges.

| Preparation | Free score at any wait, at least | Released work, at most | Disconnected work at $S \ge 7.999999$, at least | Extra work exceeds |
| --- | ---: | ---: | ---: | ---: |
| Neutral | 7.9999995877 | 0.580543299 | 0.5935696945 | 0.01302639 |
| Positive | 7.9999997669 | 0.593015691 | 0.5971433305 | 0.00412763 |

These are outward bounds from finite model probabilities. The disconnected comparison allows all 45 charge correlations to change. It uses the same inventory, with a vacant exterior and the probe excluded from connectivity. [Launch](data/release.json) · [Detector and controls](data/contrast.json) · [Premises and calibration](PREMISES.md)

## Why the price follows

For each ordered exchange from charge word $q$ to $q'$, let $r_q$ be the transverse displacement at release and $U$ the free step. The compensated return leaves the difference $(U^{n+10}-I)(r_q-r_{q'})$ at wait $n$. Since $U$ preserves the field norm, its squared length is bounded by $4\|r_q-r_{q'}\|^2$ ([`rotation_bound`](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/contrast_floor/Score.lean#L40)). With action 18 and moving frequency at least one, the vacuum overlap loses at most $\|r_q-r_{q'}\|^2/18$. Each word has eight eligible exchanges. Summing all 648 losses with weight 1/81 gives the two score bounds. [Detector construction](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/contrast_floor/README.md)

A valid word specifies three weak positions and the minority group, four choices with three possibilities each. A swap changes one choice. The three-point adjacency has eigenvalues 2, −1, −1. Adding it over the four choices gives 8 on the constant vector and at most 5 on its orthogonal complement. Within each recorded placement, split the square roots of joint word probabilities into uniform and orthogonal parts, $z=u+v$. Cauchy–Schwarz bounds each pointer contribution by the product of the corresponding square roots. Therefore, summing over placements,

$$
8-D \le S \le 8\|u\|^2 + 5\|v\|^2,\qquad \|u\|^2 + \|v\|^2 \le 1.
$$

At $D=10^{-6}$, [`concentration`](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/contrast_floor/Score.lean#L11) gives $\|v\|^2\le D/3$ and $\|u\|^2\ge1-D/3$. The [neutral](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/neutral_floor/README.md) and [positive](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/charged_floor/README.md) placement searches give the least uniform disconnected mean $F$. Each word's gradient cost $h$ lies between 0 and 12 from six units of each sign and maximum resistance below six. The transverse contribution is nonnegative. The reverse triangle inequality gives

$$
\sqrt{W}\ge\|\sqrt h\,z\|\ge\sqrt{F(1-D/3)}-\sqrt{4D}.
$$

The difference is positive. Squaring with outward rounding gives the disconnected column ([`separation`](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/contrast_floor/Score.lean#L20)). Lean checks the scalar implications. The [independent calculation](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/contrast_floor/audit.py) checks the field and detector bounds using the separate placement census. Sampling would require a simultaneous lower bound on the score and upper bound on work, including bias in the two-angle length. The smallest score margin is about $5.87\times10^{-7}$.

## What fails when the charges are disclosed

Recording the nine charges leaves the work and charge probabilities intact while distinguishing every interfering alternative. The controller may request whole exchanges and wait any number of free field comparisons. Each history has its own budget of launch work plus $10^{-6}$, with no borrowing. Every exit in the [receipt](data/breakup.json) stays at or below launch work. A protected record admits no exit even with that allowance.

| Preparation and probe | Equal-charge exits | Other exits | Protected out of 81 |
| --- | ---: | ---: | ---: |
| Neutral, fixed | 54 | 16 | 11 |
| Neutral, mobile | 63 | 12 | 6 |
| Positive, fixed | 78 | 3 | 0 |
| Positive, mobile | 78 | 3 | 0 |

On neutral record 69, exchange 6 with 9, wait four comparisons, then exchange 38 with 39. The saving exceeds 0.000767. On record 47, only the 9–37 move can lower work initially among charge-changing moves. All nonreturn continuations exceed the budget even after the initial saving. Returning restores the initial residual bound, so repeated cycles cannot help. Every other protected record meets a barrier on its first charge-changing move. [Path proof](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/unconditional_breakup/PROOF.md) · [Independent checks](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/unconditional_breakup/AUDIT.md)

The lowest disconnected endpoint work is 1/3 for either inventory. The starting work exceeds it in every sharp record. These are field costs only. The controller, its memory and communication have no price here. Booked disassembly gives no spontaneous lifetime. Quiet services preserve disconnected controls too.

## Scope and reproduction

The [law](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/SPEC.md) supplies the charge response, chart, field step, action and vacuum. The source, coherent control, detector and probe are supplied. Layout selection used known work values. Both thresholds followed preliminary calculations. A cheaper disconnected preparation reaching the required score would refute the restricted gap. The two cheaper controls reach at most 7.833783 and 7.687756. A matched changed-law test of physical binding is open.

Partial credit is forecast for the conditional separation comparison. Establishing both physical baryons requires independent identification of the constituents, including light flavours and statistics, and stability against general breakup on a common work account. The [maintainers' ruling](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) retains these outcome requirements. The continuous contrast generator in the [8 December experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/610208373a89abb7a8dcf758ae0a5dce16d01fe1/model/candidate_laws/reciprocal_seam/openwave/row_13/BINDING_PREPARATION.md) is a separate construction and supplies no premise here.

Run `python3 -I -B openwave/13/headline.py` from the repository root. The check uses only Python's standard library and the enclosed receipts. [Scope and full replays](README.md) · [Checklist](CHECKLIST.md) · [Proposed cell](CELL.md) · [Manifest](MANIFEST.sha256)
