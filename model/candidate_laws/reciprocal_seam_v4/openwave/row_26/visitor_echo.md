# A charged receiver measures the neutral source

**Two return rates give a local combination of exchange energy and pressure.** For the stationary changes with matched exteriors, the pressure change vanishes. Rates at site 2 then predict both rates at site 4 on fresh copies. The return is sensitive to the neutral material even though its electric charge never changes.

[Calculation](visitor_echo.py) · [Receivers and probabilities](visitor_echo.json) · [Native generator tests](test_visitor_echo.py) · [Three-slot proof](ProbeBalance.lean) · [Longer runs](probe_rank.md)

## 2a · Who records what

Use the six [ordered names](offset_inputs.json) in each of 1235, 1544 and 21352 on Level 202 r13952, campaign `20261213-v4-r13952-01`, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [registration](probe_guide.py) joins the [measured contacts](../row_27/guide_scale.json) to [reciprocal priorities](probe_priority.json). The experiment is a simulated follow-up. It supplies fresh preparations, matched starts, sufficient continuing records, held exteriors and repeated trials. The numbers are calculated probabilities.

Prepare three neutral uppers among three vacancies before the B contacts. At one of sites j=2…5 attach the enrolled side neighbour. This neighbour starts with a colour single or a lower on separate copies, charges +1 and −3 in thirds. Set every active seam initially to zero. Keep the [supporting charges](../row_27/visitor_balance.md) outside the active tree. At 1235 site 3 the original −3 on the spoke belonged to a different preparation. With three active links and a neutral centre that reading violates the initial balance. The optional +3 offset in the calculation is a driven arithmetic control only.

Each receiver counts its own continuing records including waits. Follow the [registered exchange](../../SPEC.md#the-local-comparison) in the enlarged priority order. On the second opportunity to meet its parent the neighbour answers whether its original charge is home. Count every trial. The two contacts are three writes apart. Neither a local label inquiry nor a visitor location test occurs in between.

## Why the two rates suffice

There are two ways to be home. The visitor can stay twice, or enter, stay at the parent through two other contacts and return. A detour cannot return in time because no guide edge repeats between the two spoke contacts. Write U for the unprobed neutral turns in this experiment and V for the same product omitting the two incident turns in that interval. For charge z, put d=z²/108, g=π/4 and w²=g²+d²/4. Removing the common phase, the local stay and transfer amplitudes are

    a = exp(−i(g+d/2)) (cos w + i(d/2) sin(w)/w)
    b = exp(−i(g+d/2)) i g sin(w)/w .

The home map is αU+βV with α=a² and β=b²a² exp(−2id). The last phase is the cost of the held spoke during the two intermediate writes. With O=U†V the probability is

    |α|² + |β|² + 2 Re(conj(α) β ⟨O⟩).

After subtracting the first two terms, the rows multiplying the real and imaginary parts are approximately (.006944,−.249905) and (.061888,−.242374). Their determinant exceeds .0137. [Three pilot preparations](../row_23/visitor_clock.md) calibrate the required combination directly.

**Independent checks.** At the first contact the probability is independent of every neutral input. Recording that first answer on a separate trial and ignoring its value removes the interference term exactly. Dropping the electric price makes the two rows identical. Direct exponentiation of the 140-dimensional generators reproduces the full two-path effects within 10⁻¹³ per entry.

## Which neutral appointment does this measure?

Count the site's earlier incident guide turns before the first spoke contact and add one. This places the comparison between the two omitted guide turns. The neutral schedule at that cut includes disjoint contacts. The code checks the full operator in all twelve placements, using the [cut table](../row_23/visitor_clock.md). These are equivalent effects on the inputs. The neutral and charged clocks have separate schedules.

At this cut let X and Y be the upcoming and preceding odd projectors, Tₓ=I−(1+i)X and similarly for Y. The overlap is Tₓ†Tᵧ†. With [site exchange and pressure](../row_23/neutral_stress.md) q=X+2Tₓ†YTₓ and H=q−X−Y, the [Lean identity](ProbeBalance.lean) gives

    W = I + Im O − Re O = 3q/2 − H .

Here Im and Re are the Hermitian parts. The identity holds on arbitrary binary inputs. A third letter adds −3/2 times the three-letter antisymmetrizer to the right side. A distinct-letter product misses the binary formula by −1/4.

## 2b · What can the observers agree on?

For [all four steady changes with equal exteriors](shared_source.md), write c and b for changes of the odd rates at 34 and 23. Exact integer products give ΔH=0 at the queried cuts and

| Site | Re ΔO | Im ΔO | Δq |
|---|---:|---:|---:|
| 2,5 | −5c+9b/4 | −5c+15b/4 | b |
| 3,4 | 2c−3b | 7c/2−3b/2 | b+c |

An absolute error ε on each **difference** of home rates gives at most 20.49ε on Δq with ideal calibration. Each row also determines c,b separately. For the [equal-total F and R changes](profile_area.md), C=1/2048, the +1 return at site 2 changes by 1.214809C and −.460761C. Site 4 gives −.860782C and .177014C as predicted. The two inward changes have opposite signs, failing the proposed positive enclosing-area response. [Two visitors](pair_probe.md) give a separate control on shape. The local exchange units still need a link to physical stress, common proper time and the response of measured areas.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.visitor_echo`. With the source drive mounted, call `probe_guide.registration(mounted=True)` to check the archive. From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ProbeBalance.lean`.
