# Can returning to the same charged partner distinguish the neutral tag?

Two retained comparisons at the same mixed seam distinguish whether two independently prepared orbital polarizations have matching or crossed signs. The signed exchange score is **0.495764** for matching tags and **0.289599** for crossed tags. Every pair still gives one forward mark exchange on half of all starts when the comparison signs are pooled. The same-event sign record carries the selectivity. [Executable](neutral_partner_return.py) · [Observer receipt](neutral-partner-return.json)

## Appointments and clock calibration

At archive row 7,961,444, the internal seam (8,9) records bytes 54 and 78 in sweeps 1 and 2. Between those appointments only port 8 receives a gateway turn, with row 7,961,449/10 and shared byte 42. The other two gateways have identity turns at every setting. Port 9 is untouched. The first-sweep enrolment verifies all 60 internal bytes of the two owners, the shared byte and both terminal readers' 48 bits. The independent S3 capture verifies the sweep-2 mixed booking. [Archive enrolment and second bank](NEUTRAL_PHASE_CURRENT.md)

On separate copies the clear and marked readers compare the positive circular line with its stationary axis after the intervening gateway turn. Both simulated stations independently measure the two Ramsey quadratures. The finite gateway phases are ±0.541653 and ±0.411399 rad, respectively. The conjugate lines supply the two possible prepared tags in each sector. The angular calibration uses the recorded booking as the exposure. The return uses that posted count on the prepared pair. It supplies no physical frequency or energy conversion.

## Compare the two signs on the same transfer

After the first retained comparison the two stocks may be in their original positions or exchanged. In one contribution to the final forward transfer, port 8 holds a clear orbital during the gateway turn. In the other it holds the marked partner. The second retained comparison recombines these contributions. On every start the observers keep both signs $s,t$, then check whether the calibrated mark moved from 9 to 8. The score is $st$ on that event and zero otherwise. The signed transfer and both signs share one trial denominator.

For circular phases $α,β$, the two routes have phase difference $α-β$ and equal branch magnitude $1/4$. The forward-transfer probability for each sign pair is $[1+st\cos(α-β)]/8$. Summing the four signed outcome probabilities gives a score of $\cos(α-β)/2$.

| Prepared return | Pooled one-mark exchange | Matching minus crossed score |
| --- | ---: | ---: |
| Both comparisons retained | 1/2 | +0.206166 |
| Copy the intermediate route | 1/2 | 0 |
| Park the intervening gateway turn | 1/2 | 0 |
| Ordinary first comparison, retained second | 1/2 | 0 |
| Clear blank | 0 | 0 |

Both simulated stations use 262,144 starts per setting. They measure the matching-minus-crossed score as 0.205256 and 0.205162. The receipt gives simultaneous 99% bounds for the sign and phase banks. Copying the route removes the parity correlation. Parking the gateway preserves that correlation and removes its dependence on the launched tags.

The retained interaction establishes phase-dependent joint selectivity for these prepared orbital tags. The ordinary material updates preserve both sectors. The original run records comparison outcomes and uses separate material delivery. Both calibrated partner tags belong to the same charged sector. The electroweak dictionary requires a measured charged-current coupling, and assigning a neutrino flavour requires an independently identified charged partner at that interaction. [Finite charged-current dictionary](../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [OPH flavour premises](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L647)

From the research root run `.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.neutral_partner_return`.
