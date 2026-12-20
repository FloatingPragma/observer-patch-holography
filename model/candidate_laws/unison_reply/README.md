# Unison Reply

**Who pays for the field change?** Observer 0 distinguished an electric
contribution from zero in 48 of 48 controlled settlements. In three
fresh pairs, the same release orders, load changes and detector signs
accompanied different field costs. Those readings alone cannot balance
both releases. The independent clock comparison missed its threshold.
[Work, clock and reset tests](cut_clock/README.md)

**What is the smallest memory for the next appointment?** One ordinary
settlement separates three cases in the tested rule. A minus sign,
no reading and a plus sign each need a different price. Those prices
predict all 800 next lists on six reserved starts. In a separate
controlled test observer 12 can distinguish two incoming preparations
and observer 11 can recover the answer from the next contact order.
[Clock comparison, simpler control and limits](crossing/README.md)

**How often does another observer see a change?** On six ordinary
starts, changing one detector input at a time changed 54 of 175
next orders. Transfers changed in 16 pairs. Twelve pairs reached a
separate instrument by consent. With fresh errors the observers identified
the transfer history in 14 of 24 trials, consistent with chance. In a
separate experiment one sensor distinguished two transfers while missing an entropy
variation. [Measurements](rim/README.md) · [Limits on area from counts](rim/BALANCE.md)

**Can the measured sign of a moving excitation change a later repair at another home?** Yes, on a selected 20-home preparation. The sign at home 11 changed which contact came first. With one controlled pair of offers the observer at 16 then received a vacancy at phase π and stayed single at phase zero. With the original offers it stayed single at both phases. The experiment shows how a classical report after a quantum measurement can change a later current. Coherent transfer to the second home remains open.

[Candidate tests](../REQUIREMENTS.md#one-encounter) · [Rule and ordinary starts](PLAN.md) · [Appointment forecasts](FORECAST.md) · [Local information](LOCAL.md) · [Executed law](law.py) · [Independent delivery check](records.py)

## 1 · One change to Thread

Keep [Thread's read and reset](../unison_thread/law.py). At a home let $q$ be its load minus one. Let $h$ be its sign on the preceding write, zero for no read. A read requires a changed load ending single, hence $hq=0$. On each contact let $d=q_i-q_j$ and orient the preceding central reading $c$ from the lower numbered endpoint $i$ to $j$. Rank contacts by decreasing

$$d c - |d|(1+h_i+h_j)/2.$$

Use the original ballot on ties and at the opening. Thread omits the signs. Reply uses an existing record for one write. No extra quantum register is introduced. The sign convention and coefficient are declared. [A range of coefficients](FORECAST.md) remains observationally equivalent for the measured rankings. The ranking presumes access to both endpoint reports.

**What this work measures.** With $K(c)=c^2/2$ and $U(h,q)=h q^2/2$, the priority is $-|d|$ times the change in $K+U_i+U_j$ for a unit move toward balance if that contact happens first, with zero move on equal loads. The [Lean calculation](Work.lean) also sums the actual moves with the signs held fixed. Replacing a sign at the next close removes the accumulated site contribution. On the six ordinary starts [four positive and five negative contributions](phase.json) occur, each of magnitude one half in score units. No independent reservoir has been measured to pay this amount. The noisy meter proxy does not establish conservation of physical energy.

## 2a · What the observer at 16 can compare

Use start 1990003 on L0. On each active write the origin's reference interval is $\pi/(6\ln 3)$. Write numbers below refer to each origin's journal. Cross-home analysis uses the reports delivered to 0 at seal. No physical flight time is inferred from the scheduler.

The [selection rule](PHASE_PLAN.md) found [two eligible releases](phase.json) on the six already inspected starts. At the first, the vacancy from 10 moved to 11 before cancellation against 16 on the second write. Its transported hand was read at 11. The relative phase applied at 10 is a supplied preparation setting. Using the recorded contacts and meters, the [reader](turn.py) propagated the calibrated hand to the detector. The [predictions](turn_prediction.json) were saved before the three additional phase runs. The phase-erased calculation gives 0.315709 for each setting. It is a theoretical control.

| Phase at 10 | Predicted probability of plus at 11 | Sign recorded at 11 | Next visits at 11 | Closing load at 16 on write 3 |
|---|---:|---|---|---:|
| 0 | 0.629365 | + | 16, 10, 12 | 1 |
| π | 0.002053 | − | 12, 16, 10 | 1 |
| π/2 | 0.289505 | + | 16, 10, 12 | 1 |
| −π/2 | 0.341913 | + | 16, 10, 12 | 1 |

All four coupled runs had identical closing loads and meter readings through settlement. [Original phase readings](turn.json) · [Receipts](turn_receipts.json)

### Why two contacts can change the result

At close 2, home 12 alone has a vacancy and 19 alone has a double. Condition on the preceding reports, leaving the sign at 11 to vary. Read backward from 16's last slot on write 3. Its earlier contacts through 7 and 6 involve only singles. With plus at 11 the entire history relevant to 16 starts with singles. With minus, 11 first meets 12. For 16 to close vacant, 12 must keep the single on that first split and 11 must keep the single when it meets 16. The [four-case enumeration](exchange.py) and an [independent backward walk](test_phase.py) check the dependency sets.

Under independent fresh fair offers the conditional vacancy probabilities at 16 are therefore **0 and 1/4**. With the supplied detector model and the other reports fixed, the expected load is $3/4+P(+)/4$. Its predicted difference between zero and π is about 0.157. The coupled runs provide no frequency estimate for this difference.

### A deliberately selected control

After inspecting both ordinary offers we [specified one exchange](EXCHANGE_PLAN.md) on edge 9 (11–12) on write 3. Both arms exchange the actual offers before the split and port turn. All other opening draws are unchanged. We ran both full spheres from the beginning to consent.

| Phase | Third-write words at 16 in slot order | Reciprocal word at 11 | Load at 16 |
|---|---|---:|---:|
| 0 | 40, 40, 40 | 40 | 1 |
| π | 40, 40, 28 | 12 | 0 |

The four ternary digits of a word give own and partner loads before and after the contact. Thus 28 records $(1,0)\to(0,1)$, with reciprocal word 12. The current into 11 increased by one. Both arms enter write 3 with the same links and use the same loop gradient before the kick. The measured difference π minus zero is **+1 on edge 10 (11–16)** at close 3 and in both opening meters on write 4. The other edges show zero difference at those comparisons within $10^{-11}$. The exchange can change a local rotation too. The set of hands read differs on write 3, so later sign changes cannot be assigned to propagation by matching random draw positions.

[Measurements and conditional table](exchange.json) · [Exchange receipts](exchange_receipts.json) · [Actual deliveries](exchange.npz)

### What stayed visible when the current stayed fixed

With [both offers exchanged](PREFIX_PLAN.md) on write 3, homes 10 and 16
recorded the same change of contact word from 40 to 30 at phase π.
All net transfers and closing meter readings stayed fixed. Count the
shared fact once. Moving probability from zero phase to π at equal weights
on four settings gives an [entropy slope](readout.json) of ln 3.
Equal weights on just those two settings give zero. The
[finite implication](Survey.lean) depends on the chosen variation.

On a [separate panel](LAST_PLAN.md) of 20 conditioned openings, all
12 available appointment forecasts held. The two reserved partner
words also [matched Thread](last_check.json). The [ordinary starts
and controlled clock test](crossing/README.md) distinguish the rules
by testing whole lists and examine a separate sign at 12.

## 2b · Scope and reproduction

Each of the six Reply starts, six Thread controls, three additional phase runs and two exchange runs used the [pinned Collider](receipts.json) for every forward pass. The independent native pass in a second legal order had to agree through settlement. Homes 0 and 19 received matching active histories with separate seals. Two recipients establish agreement on this record. A universal service-order proof and a shared spacetime require further tests. The original arrays, full digests and seals were verified again after enabling the exchange control.

### Which [encounter tests](../REQUIREMENTS.md#one-encounter) does Reply meet?

| Test | What the records decide |
|---|---|
| X1 · Phase | Observer 12 classified 143 of 192 controlled signals correctly. A measured sign at 11 suffices to relay the information. The quiet counts differed and a direct phase-erasure experiment remains open. |
| X2 · Current | Observer 16 saw a unit transfer in the selected exchange. The reversed cut, neutral comparison and full gauge response remain open. |
| X3 · Energy | The priority has a work identity. No independent record pays the reset cost or measures recoil. |
| X4 · Clock | Observer 11 recovered the sign in the return order. A third reunion predicted on independently calibrated clocks remains open. |
| X5 · Gravity | [Two variations](rim/BALANCE.md) exclude a common strictly increasing area assignment to one causal count under the tested entropy and fixed-volume hypotheses. A measured proper volume, physical entropy and independent area response remain open. |
| X6 · Memory | The three prices passed on six reserved starts. A constant price failed on four. The [allowed intervals](crossing/audit.json) leave multiple choices within this class. |

These comparisons use different preparations. They supply no single
encounter establishing a physical 3+1D reconstruction.

From the repository root with its Python requirements, run the readers on sealed deliveries. For fresh reproduction use Node and a sibling Collider checkout containing the commit in the receipt. These commands compare every regenerated array and receipt when the originals exist. Exact regeneration uses the recorded numerical environment.

~~~sh
python -m model.candidate_laws.unison_reply.forecast
python -m model.candidate_laws.unison_reply.local
python -m model.candidate_laws.unison_reply.phase
python -m model.candidate_laws.unison_reply.turn
python -m model.candidate_laws.unison_reply.exchange
python -m pytest -q model/candidate_laws/unison_reply
(cd Lean && lake env lean ../model/candidate_laws/unison_reply/Work.lean)

python -m model.candidate_laws.unison_reply.packet ../large-defect-collider
python -m model.candidate_laws.unison_reply.turn ../large-defect-collider
python -m model.candidate_laws.unison_reply.exchange ../large-defect-collider
~~~
