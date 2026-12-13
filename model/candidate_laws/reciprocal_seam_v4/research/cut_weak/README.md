# Who pays for opening a pair and moving it?

**On both camera trees the same strict opening costs 6/5 on one link and 14/15 on the other.** Each isolated moving contact balances the changing cut work against its exchange sign. Switching contacts leaves a measurable difference. A universal price per double cannot cover both openings, and balancing motion on one contact does not settle the cost of switching.

[Calculation](study.py) · [Checks](test_study.py) · [Camera preparation](../../../reciprocal_seam/openwave/row_14/camera_release/README.md) · [Registered v4 comparison](../../SPEC.md#switching-contacts)

## What the owners compare

Use the two overlapping layouts I and II of release `20261203-electric-seams-v1`, Level 202 radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Number the nine holders 0 through 8 in receipt order and the companion 9. These are local indices. Owner 1553016904 is at 4. The archive supplies the contacts, two strict inputs and six colour stocks. **These are predictions on fresh preparations.** Use the camera's replaced and filtered colours, two odd weak pairs from the registered writes, a fixed empty exterior and no intervening record of which partner carries charge. The archived colours have zero overlap with that filter. Keep the companion coherent for the motion test.

Cut one tree link. On matched copies compare the counts and signs of returned exchanges within one side. For d colours or weak directions, the square of the sum of their currents is

    C_d = n(d²−1)/(2d) + Σ_{i<j} (S_ij − I/d).

Here n counts the corresponding singles, S gives the even minus odd frequencies, and all exchanges include the electric translations. A double counts as two weak labels for Y and zero for C₂. The complete preparation is a singlet with total Y zero, so either side gives the same square. A common frame, coherent compensated comparisons and fixed exterior are supplied. This obtains a mean on separate copies. It does not implement a many-holder current measurement at a single link.

**Changed price.** Replace the electric work by D, the sum over links of

    D_e = (4/3)(C₃ + C₂ + Y²/60),      Y = 2C − 3W.

C and W count colour and weak labels. In the metric 2 tr(TₐTᵦ) = δₐᵦ the electric generator Q = diag(1,1,1,0,−3) has squared length 24. Its one projection thus contributes (4/3)q²/24 = q²/18 in the old work units. Adding that term again changes the metric. Common normalization across the three factors is a hypothesis. Lie closure alone leaves their relative prices free.

## Repair and motion on the same scale

A strict double beside a vacancy opens to an odd pair in each collar. At the vacancy end the old Y changes by −3, the colour count stays fixed and the weak square gains 3/4. In either order the second strict pair lies wholly to one side of the first cut. Every other cut keeps both endpoints together. Thus ΔD = 6/5 − 2Y/15, with Y taken before the opening. The old electric mean alone changes by 1/4 − q/6.

| Opening from double to vacancy | Initial vacancy-side (q,Y) | Electric only | Common metric |
|---|---|---:|---:|
| 0 to 9 | (0,0) | 1/4 | 6/5 |
| 6 to 3 | (1,2) | 1/12 | 14/15 |

The two writes together cost 32/15 before activating motion. A constant double price cancels in the difference 4/15. This does not measure work furnished by repair, its collar or an apparatus.

At a moving contact e keep g = π/4 and exponentiate −i(D + Kₑ)/6 with Kₑ = 6g(I−Sₑ). Every other cut keeps the two endpoints on one side. Its price commutes both with the exchange and with Dₑ because cuts on a rooted tree are nested or disjoint. Thus ΔD = 6g Δ⟨Sₑ⟩ for a fixed contact. All 18 checks agree within 10⁻¹¹. The independent full swap column uses rational pair correlations. The coherent column evolves all five colour and two weak singlet directions and both addresses where needed.

| Link | ΔD after full swap | ΔD after one coherent visit |
|---|---:|---:|
| 0–1, either layout | 2 | +0.990373 |
| 6–7, either layout | −2/3 | −0.332976 |
| 4–5 on I | 0 | 0 |
| 4–5 on II | 0 | +0.682425 |

The last pair starts odd in both. On II the cut also includes other colours. The cut square and the exchange need not commute. Pricing a visit by the full-swap endpoint difference would miss that signal.

## A switch with an independently checkable discrepancy

On fresh copies use A = 0–9, then B = 0–1, then return to A without a third visit. The three possible colour locations 1,0,9 give relative D of 0,2,8/3. A leaves the initial odd pair unchanged up to phase. B moves the colour to 0 with probability

    p = g² sin²(ω)/ω² = 0.495186533,      ω² = g² + 1/36.

The companion at 9 cannot receive colour yet. The new A sign is −(1−p). Compared just before successive A visits, the change in D + K_A is (2−6g)p = **−1.343138495**. The separate switches contribute −4.712388980 and +3.369250485. These are required transfers in this account. No reservoir reading has certified them. Keeping D + K_A + K_B active for both counts conserves that sum and predicts colour at 9 with probability **0.556930**. This control changes the motion and requires an overlapping interaction.

## What the companion changes for row 14

Place one weak label anywhere in each triple A,B,C. On the side away from 9, all 27 choices on each layout have m = 1 to 4 cuts containing exactly two weak labels. These always belong to B,C. A cut with one or three weak labels costs the same for either total weak singlet. Each two-label cut favours odd B,C by 8/3. This selects the strict pair profile, with exceptional group probabilities (0,1,1)/2 given either companion result. The old camera's outer even filter gives (1,4,1)/6 at extra mean price 2m/3. No relaxation into a minimum has been shown.

Interchanging upper and lower gives identical common spectra. As a separate control, charging q²/18 alone makes the complete ten cheaper for N than P on every placement in both profiles. Removing the companion link adds 1/2 to N minus P. For the strict profile on II, nine placements then favour each sign and nine tie. Adding the electric term on top of the common metric gives the same mean differences on these fixed mirrored preparations, with a changed electric coefficient. [Reassigning regional prices](../price/STAR.md) still leaves whole-system comparisons unchanged. No rest ordering or row credit follows.

Run from the repository root. Omit `--mounted` for deposited data only.

    m=model.candidate_laws.reciprocal_seam_v4.research.cut_weak
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_study"
