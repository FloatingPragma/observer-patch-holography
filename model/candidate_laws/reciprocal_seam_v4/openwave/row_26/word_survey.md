# Three receiver answers balance a contact record

**Keep both kinds of miss.** At the uniform five-holder reference the entropy of the three receiver answers, conditional on the tag sent, cancels the first variation of the contact entropy. The coefficient is one for either contact instrument, including coherent changes of the preparation. Recording the contact on the very copy used for transmission can destroy this balance.

[Probabilities](word_survey.json) · [Calculation and checks](word_survey.py) · [Contact records](contact_words.py) · [First replies](first_replies.md) · [Earlier survey](edge_survey.md)

## 2a · The held receiver test

Use the same [Level 4 bridges](shared_relays.md) 291–290–481–483–480 and fixed exterior. The receipt pins the manifest, archive and contact calculation. These are supplied trials following release. A serves links 1,3 and B serves 2,4. Start from independent uniform colours I/243. Use nats throughout and condition on the supplied settings before averaging.

* **Local trials.** At the first B, between counts one and two, 483 and 480 take the contact reading. Retain the first colour x and the bit for change in time or successor across the pair. Choose uniformly from the four aligned bases and, for successor, the two orientations. Write H for the entropy of the six answers.
* **Remote trials.** On fresh copies of the same preparation leave the first A and B untouched. At count two replace 481 by a uniformly chosen one of the twelve rays. At count four 480 reports the sent colour, its successor or its predecessor in that basis. Write T for mean match and R for the entropy of the three answers conditional on basis and sent colour. All other contacts stay live. Count continuing records, with no proper-time conversion.

Let p be the odd probability on 483–480 just before the first B. This turn preserves the sign. The [two-contact hit effect](first_replies.md) and [word effects](contact_words.py) give

    Pr(bit) = (1+p)/4,      T = 5/12 + p/4.

At p₀ = 1/3 on the uniform reference, each local x has probabilities 1/9 for yes and 2/9 for no. Every receiver row is (1/2, 1/4, 1/4). Thus the log ratios are equal and enter with opposite signs. For every variation on this support,

    δH = ln(2) δp/4,       δR = −ln(2) δT = −δH.

For finite changes, ΔH + ΔR equals minus the sum of the two mean relative entropies to their respective reference rows. This follows by cancelling the same linear terms exactly. By reducing each divergence to the binary event and applying Pinsker and Jensen the sum of entropy changes is at most −4(ΔT)². These are two marginal comparisons on separate trials. The binary hit entropy alone has zero slope. Mutual information between sent and received colours at known basis has the opposite slope to R because the unconditional receiver is uniform at reference.

The [up and down perturbations](edge_survey.md#why-the-first-survey-cannot-distinguish-the-arms) now use **I/243 ± D/10000**. They stay positive since ‖D‖ ≤ 7. The earlier partial-trace and through-count-three cancellations depend only on D. Thus the initial replacement signals and their entire echo histories still agree. The delayed hit differs.

| Launch | T | T after recording both colours at B |
|---|---:|---:|
| Reference | 1/2 | 1/2 |
| Up | .49595 | .4989875 |
| Down | .50405 | .5010125 |
| Plus | 43/96 | 187/384 |
| Minus | 55/96 | 199/384 |

The up minus down receiver slope is +.0081 ln(2) ≈ .0056145 nats per unit admixture from reference. Absolute hit errors ≤ ε cost at most 2 ln(2) ε in this comparison, with reference calibration and independent local errors additional.

## The same test with a readable clock

The [clock preparation](contact_clock.py) has a coherent wait return of 1/360 in its [calibration](contact_clock.json). Use its whole first A record, retaining the two leading colours, two change bits and waiting colour. The complete words are uniform at reference. As a result the coarse entropy Hₐ has variation ln(2) δ(p₁+p₃)/4, with odd rates on links 1 and 3. For arbitrary perturbations average the conditional entropies over the four common bases. Every trial below is rotation invariant, so one basis also suffices there.

**Two single transmissions.** Leave the first A untouched on fresh copies. At count one send 481→291 or 480→481, reading at three. In a fraction t of the clock source's high preparation mixed into the reference, both hit rates are 1/2 + t/60. Indeed the high preparation commutes with every permutation and has odd rate 2/5 on every pair. At reference both rates are 1/3 for odd, including link 3 after the receiver's concurrent turn on link 2, checked by integer traces. Common colour symmetry gives equal miss probabilities. Thus the two receiver entropies have combined slope −ln(2)/30, cancelling the independently measured +ln(2)/30 on the whole matching. The opposite clock phase and the uniform control both give the same reference hits. These replies alone cannot fix the wait phase.

**A control and repair for other directions.** Substitute a uniform odd pair on 481–483 with the rest independently uniform. The concurrent turn halves the odd excess seen by 481. The two single transmissions give slope −ln(2)/12 against +ln(2)/6 locally. Keep the 481→291 trial and on another copy send **both** 480→481 and 290→483 simultaneously at one, reading at three. Use independent tags and condition each receiver's marginal only on its own intended tag. The other incoming tag averages to I/3, so each busy receiver's contact replaces its colour by I/3 with probability 1/2 in that marginal. Each hit effect is now I/2 + (P₃−I/3)/8 on the initial inner pair. The two marginal entropies together recover exactly the missing link-3 response for every direction, including coherent changes. The sum with the 291 response cancels δHₐ. The sum uses marginal entropies, with correlations between the two replies left unpriced. On the clock mixture each simultaneous hit is 1/2 + t/120.

## What survives on one continuing trial?

Reading both colours sharply at B and keeping every result leaves odd mean (1+p)/4 after averaging over the basis. Indeed unequal colours have probability (1+p)/2 and leave odd weight 1/2. The remote slope shrinks to one quarter.

**This is the largest positive fraction on one test direction.** Consider any instrument on this pair implementing either specified colour record, even with local re-preparation. Use an independent fresh tag, no correlated side data or feedforward to the tag reader, and require the same reference receiver rows. Just before B prepare the pair

    (1−p)(I−P)/6 + p P/3

with P the odd projector and the other sites independently uniform. Pulling back through A gives an admitted launch through I/243. At fixed setting and first colour x, equality has weight (1−p)/6 and the two unequal outcomes each have weight (1+p)/12. In each across-reading cell the effect has rank one. For the time instrument the refined effects are the projector on xx and two copies of half the projector on x tensored with its orthogonal complement. On each such input block the preparation is scalar. Even for the six-answer coarse reading, equality and inequality within the same x have zero cross terms. Thus any Kraus realization produces a mixture with p-independent conditional outputs for the equal and unequal parts.

If their respective average outgoing odd probabilities are a and b, the reused mean is v = [(1−p)a + (1+p)b]/2. The reference hit requires a+2b=1. Positivity forces v′ = (b−a)/2 ≤ 1/4. No such instrument preserves the full positive slope on all variations. A coarser nondemolition sign port does preserve the hit effect, which is affine in P. It can check the sign and delayed hit on one copy, leaving the six-answer entropy to independent trials.

## Does any turn work?

Change the common exchange angle θ on all visits as a control. Write u = sin²(θ/2). The time bit has mean u(1+p)/2. The remote reader gives

    T = (1+2u²)/3 + u(1−u)(p−1/3).

To see this, trace out the replaced sender after the first leg. For tag projector X, swap S and incident pair ρ, the relay and receiver now have

    (1−u)ρ + u X⊗ρ_receiver + i c [X⊗I,ρ],     c = sin(θ)/2.

The last match effect is (1−u)I⊗X + u X⊗I + i c [I⊗X,S]. Average using mean X = I/3 and mean X⊗X = (I+S)/12. The double commutator averages to P−I/3, giving the term in c² above.

For 0 < u < 1 the time-word and receiver entropy slope per unit change in p is u times

    L = ½ ln[(3−2u)/(2u)] − (1−u) ln[(1+2u²)/(1−u²)].

Only half transfer gives zero. Up to u=3/4, L′ is the sum of −3/[2u(3−2u)], the second logarithm and −6u/[(1+u)(1+2u²)]. The first is at most −4/3. The logarithm is at most ln 2 up to 1/2, then below 2 while the last term is below −.8. Thus L decreases through its zero at 1/2. From 3/4 onward L is negative. Full transfer has zero receiver sensitivity and time slope −ln(2)/2. No transfer is blind. Either angle sign works at half transfer.

## 2b · What this tests

If the initial survey suffices for a proper-volume match and H supplies the bulk entropy of the same region, [G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) requires the positive up minus down response η δA = δR. The delayed three-colour measurement has exactly this variation without fitting a gain. Identifying that conditional uncertainty with physical area, the initial survey with proper volume and the later signal with the original boundary all remain independent premises. The calculation alone gives no gravitational force.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.word_survey"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.word_survey"
~~~
