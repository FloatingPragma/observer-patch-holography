# Can the particle calibration weigh a channel of the released nine?

**2a · On the P launch one resolved transfer contributes −.03380916 of the −.03726795 mean electric change on the companion link.** The two holders can check the sign even when the hop frequency alone cannot distinguish opposite price changes. Copying the hop before reading the sign would erase the comparison.

[Results](contact_work.json) · [Calculation](contact_work.py) · [Independent contact checks](test_contact_work.py) · [Whole switch account](rest_binding.md)

## Two contacts and one held prediction

Use the particle team's [D–L calibration](../row_26/contact_transfer.md) at 1597177739 and 1597177738. The two first-visit hop and odd frequencies on the L-centred star give exchange g = π/4 and k = 1/27 on the short branch. Keep these values fixed. The transfer hypothesis is the same [registered generator](../../SPEC.md#the-local-comparison) per visit, including signed electric price kE²/4 on a link with E in thirds. These generator prices are in radians. The work reporting convention of `Sector.work` multiplies them by six.

Use separate [N and P singlet launches](nine_native.md) on the ten Level 202 r7904 holders, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups with fixed zero exterior and parked faces. The two ends of link 8, **1557806850 and 1557806862**, count A and B from release including waits. Restore their exchange at C. The star and the ten share a contact law. They have different clocks and preparations.

Immediately before C the charges in thirds are X and Y. X can be +1, 0 or −3. The companion Y is fixed at −3 on P or 0 on N. On fresh copies read the first holder's mean charge μ in thirds and the preceding cut's mean square. Since E₇ = −X−Y,

    ν = ⟨X²⟩ = ⟨E₇²⟩ − Y² − 2Yμ,
    Pr(X=1) = (ν+3μ)/4,     Pr(X=−3) = (ν−μ)/12.

On the P line the **joint flag X+Y = −2** can be read as E₇ = 2 even **after C**. Its probability F is .913283164. Link 8 starts at +3 and changes to −1 on a transfer. Its signed half difference d = k(X²−Y²)/8 is −k, the same as the minus B–K launch before its field writes. The other C contacts 4 and 0 are disjoint. On this flag every colour has the same two-order evolution, even when entangled with the other holders.

## What to read at the third count

Measure on separate copies the joint frequencies H of the flag and a hop, and O of the flag and the odd exchange sign **including the electric write**. Count every attempt. The flag commutes with the exchange. Do not read either individual end charge or E₈ before asking for the sign. With ω² = g²+d²,

    H = F (g sin ω / ω)²,    O = F/2 − H d/g,
    mean electric change on this channel = 2d H = 2g(F/2−O).

The last identity follows from conservation of electric plus exchange price during this visit. On P a final positive at the companion already implies the flagged hop. The prediction **.456423701** agrees with the [full-word record](nine_native.json) .456423702. The new sign prediction is **.47816516**. An unread record of the outgoing order keeps H but gives O = F/2 = **.45664158**. This control changes the subsequent work of the apparatus. It cannot be used to reconstruct the unmarked change by the last equality.

For each other unequal pair use its own frequency and d in the same formulas. Equal labels contribute zero. Summing gives **−.03726795 on P, +.00651300 on N**, both checked against [the cut squares before and after C](nine_balance.json). N cannot trigger −2. Even on coherent combinations the −2 flag isolates P, whereas total −3 can receive both orders and the two separate net results cannot simply be averaged.

## A check without the flag

On the [phase-aligned inputs](nine_balance.md), compare (N + iP)/√2 and (N − iP)/√2 on fresh trials. Their final lower rates at 1557806862 coincide. **Their unflagged odd frequencies differ by .014560 both before and after C.** This also tests the shared phase calibration.

Only total −3 permits interference. Write x = ⟨N|Swap₈|P⟩ just before C. Fix the phase from half the plus versus minus difference in the terminal lower probability, m = .0072901465. In the U,L and L,U block put d = −9k/8, f = sin ω / ω. The product of the conjugate hop and stay amplitudes gives m = gf(df − i cos ω)x. Thus the odd off-diagonal before C is −x/2. After C it is −x/2 + dm/g by conservation, since the electric off-diagonal becomes −2dm. The imaginary contrast stays Im x. The real plus versus minus odd contrast instead falls from .00077304 to within .000002 of zero. The before-C contrasts agree with the separate full-guide calculation.

## Scope and precision

The charge checks agree within 3 × 10⁻⁹ on calculated probabilities. The post-C joint sign is a forecast verified on each native two-order block. As a sufficient resolution target, assume absolute errors ≤.0005 on the P mean charge in units of e, the cut square in thirds squared, g and k. F then costs at most .0035. On the flagged block the change of the generator after removing a scalar has norm ≤.001, hence at most .002 probability error in one visit. Allowing a further .0005 on the joint reading still separates the sign control. No such experimental precision is assumed achieved.

This is a link energy change on reconnection. It supplies neither a breakup threshold nor a common rest reference. Reassigning a price proportional to charge between the active nine and their companion leaves the complete neutral generator and every comparison here unchanged, as in the [clock test](clock_split.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$m.contact_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_contact_work"
~~~
