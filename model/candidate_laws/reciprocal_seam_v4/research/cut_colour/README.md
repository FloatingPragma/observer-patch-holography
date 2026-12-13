# Work at a strict opening and at a colour crossing

**One active contact balances. Changing the active contact can cost work.** Even tuning the current price to cancel the cost on one route fails on another route on the same camera. A strict opening has a separate price that depends on the surrounding readings. This is a test of a proposed replacement for the [v4 electric term](../../SPEC.md), with no change of law or grade.

[Replay](study.py) · [Checks](test_study.py) · [Source and local site order](../../../reciprocal_seam/openwave/row_14/camera_release/record.json) · [Current normalization](../colour/README.md)

Use fresh preparations on the two enrolled Level 202 trees, with the nine sites numbered 0 through 8 in the linked order and held companion 9. These are local indices. The endpoints agree on the two opposite signed electric readings. At matched counts from the opening compare terminal stock and interference reports on separate copies. Measure each exchange sign as even frequency minus odd frequency, retaining both outcomes and coherently transferring the matching link. Measuring a distant sign requires returned swaps along the tree and calibrated common frames. This protocol supplies the readout, the switches, their timing and the holding apparatus.

Release `20261203-electric-seams-v1`, run `level202-r7904`, deposited manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The replay checks the deposited manifest, camera, electric preparation, reciprocal enrolments and pinned site order. The archive supplies the geometry and strict inputs. Its six seeded colours have no green and zero overlap with the determinant launch below.

## What the participants compare

Root the tree at 9, with no exterior flux. For each edge e take the component away from 9. Price the sum of the currents on that component by its square Dₑ in the single-code metric 2 tr. A component containing k colours and m weak factors contributes

    Dₑ = C₃ + C₂ + (2k − 3m)²/60
    C₃ = 4k/3 + Σ_colour pairs (Sᵢⱼ − 1/3)
    C₂ = 3m/4 + Σ_weak pairs (Sᵢⱼ − 1/2).

These formulas follow by contracting an orthonormal traceless matrix basis on each block. The double counts as two weak factors in their singlet. The electric direction q on the five singles has 2 tr(q²) = 24. To retain its original E²/108 coefficient **replace** that term by rDₑ with r = 24/108 = 2/9. Adding both would price that direction twice. Lie closure alone does not require this metric or this component rule.

### Opening work

The two double holders 0 and 6 each release into a vacancy across a strict link. In each collar the two orders have opposite signs and equal probability. Across the opening only, a weak singlet on one side becomes a single weak factor there. The other complete weak pair contributes zero spin. On every other cut the entire pair is together or absent, so keeping the two link alternatives coherent preserves its full current there. Write Y = 2k − 3m before opening. The component contains the double and loses one weak factor.

    Δ⟨Dₑ⟩ = 3/4 + ((Y+3)² − Y²)/60
    Δ⟨E²/18⟩ = ((E+3)² − E²)/36.

| Opening | Child component | E before → after | Y before → after | Original work change | Δ⟨Dₑ⟩ | Replacement work change 6rΔ⟨Dₑ⟩ |
|---|---|---|---|---:|---:|---:|
| 0 to 9 | 0 through 8 | 0 → 0 or 3 | 0 → 3 | 1/4 | 9/10 | 6/5 |
| 6 to 3 | 6,7,8 | −1 → −1 or 2 | −2 → 1 | 1/12 | 7/10 | 14/15 |

Totals are **1/3** in original work and **32/15** in replacement work. A single fixed debit per double cannot balance both openings individually. These changes omit the energy of the repair apparatus, collar and initiation of release. An independent transfer measurement would have to find the compensating debits.

### Motion at one contact

Keep weak positions 0,3,6,9. Use the normalized colour determinant x of the three odd pairs (1,2), (4,5), (7,8) as a supplied probe. Use A for the exchange on 1–2, B on 2–4 in layout I or 1–5 in II, and C on 4–5. During one visit to e take

    Hₑ = r Σ_f D_f + g(1 − Sₑ),     g = π/4,     Uₑ = exp(−iHₑ).

Work is six times the generator mean. At r = 0 the motion agrees with v4 on these colour comparisons because both exchanged electric labels are +1. Idle weak contributions factor out. Cut squares commute since the components are nested or disjoint and a component Casimir commutes with all its own total generators. Every Sₑ commutes with D_f for f different from e, since both ends of e then lie on the same side. Thus for a fixed visit, also for each member of a disjoint matching,

    r Δ⟨Dₑ⟩ = g Δ⟨Sₑ⟩.

This is local balance of the **cut account**. Implementing Dₑ by a gate acting just on the two end stocks has not been derived.

On total colour singlets the B cut has colour price 7/3 + A, by taking its complement. Initially ⟨A⟩ = −1 and ⟨B⟩ = 0. The remaining cuts commute with A and B for these comparisons, with the A cut scalar on colour singlets. On the three active colours, x has weight 1/3 in the alternating representation and 2/3 in the two-dimensional representation of permutations. Indeed A is odd, and B has return −1 in the first and 1/2 on the A-odd direction in the second. In the second take A = diag(−1,1), B with diagonal (1/2,−1/2) and off-diagonal √3/2. Squaring rA − gB yields w² I. After n visits to B,

    w² = g² + gr + r²
    Δ⟨D_B⟩ = (g sin(nw)/w)².

For v4 the cut diagnostic rises by 1/2 then 1 despite identical electric readings. At r = 2/9 one visit raises it by .462233 and the B sign by .130785. The exchange work falls by exactly the proposed price increase.

### Where the balance fails

Switching from B to F at fixed preparation costs 6g⟨B − F⟩. Visit B once, switch to F, visit F once, then switch back to B. Compare the B account before the first and next visits. Net changes in work units are

| Rate | F = A, either layout | F = C, layout I | F = C, layout II |
|---|---:|---:|---:|
| 0 | 3.534292 | 3.534292 | 3.534292 |
| 2/9 | 2.731605 | 3.479537 | −.427536 |
| π/4 | 0 | 4.735436 | 4.099888 |

**No rate from zero through g makes both routes conserve this account.** For F = A the second visit acts by exp(−i(r−g)A) up to common commuting factors. With s = sin(w)/w and d = 2(r−g), the two matrices above give

    ΔW = −6g²s [(r + g/2)s(cos d − 1) + cos(w) sin d].

For 0 ≤ r < g, −π/2 ≤ d < 0 and 0 < w ≤ √3g < π/2, so the result is positive. At r = g it vanishes.

For F = C on layout I the C cut includes one colour, so it is scalar. The remaining spectator terms commute with A,B,C. In the orthonormal basis x, Bx, ABx, A acts by −1 on x and exchanges the last two. B exchanges the first two and negates the third. C negates x and exchanges the last two with a minus sign. These identities follow from the transposition relations and ACBx = −Bx, since BACB exchanges the first two whole pairs of x. At r = g the B visit gives coefficients (1+it+2h, it+h, −h) up to phase, where t = sin(√3g)/√3 and h = (cos(√3g)−1)/3. The C visit acts by exp(−ig(A−C)), exchanging the last two coefficients with factor −i. The B sign changes from t² to −(t−h)², with A unchanged. Thus ΔW = 6g[t²+(t−h)²] > 0.

This excludes the stated active price without switch work. It leaves a measured controller, other energy readings and other dynamics open. A difference in the predicted signs can test the dynamics. Identifying this sum with a transferable energy also requires a calibrated work source or sink.

### Does low colour cost force this launch?

No, even at the opening positions. For k fundamentals the cut colour floor is zero for multiples of three and 4/3 otherwise, by triality and the SU(3) quadratic Casimir. The [integer checks](test_study.py) attain all those bounds together with the product z of two three-colour determinants on (1,2,5) and (4,7,8). The squared overlap with x is 1/3. In layout I both x and z attain 28/3. In II z attains 8 and x averages 10. The 4–5 edge in II isolates the last triple, which must be a singlet at the floor. The root cut forces total colour neutrality, leaving z as the only minimum there up to phase. This is a comparison at fixed placements. It establishes neither dynamical preparation nor stability against relocation.

Run from the research root. The replay closes the span of the supplied launch under all fifteen colour transpositions in 729 words, checks invariance to 10⁻¹² and evolves the resulting five-dimensional space. Tests compare the analytic expressions to 10⁻¹².

    m=model.candidate_laws.reciprocal_seam_v4.research.cut_colour
    .venv/bin/python -B -W error -m "$m.study"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_study"
