# Neutral phase and partner selection on one exchange

On seven held bookings from the Level 202 10M slice, retain both mixed-contact comparison signs and read the signed transfer, the outgoing marked partner tag and the neutral phase on the same arrival. Equal signs preserve the prepared two-line phase with a Bell fidelity lower bound above **0.991**. Opposite signs distinguish matching from crossed orbital tags, with charge-rate imbalance above **0.908**, and bound the Bell fidelity below **0.676**. These are simultaneous 99% bounds from two simulated banks per setting. [Replay](neutral_partner_fidelity.py) · [Counts and exact probabilities](neutral-partner-fidelity.json)

## Bookings and independent references

Use internal contact (8,9) at row 7,961,444, the intervening gateway at port 8 from row 7,961,449/10, and the next mixed contact. The first sweep enrolment and independently captured following contact bind this order. Use every odd held sweep above 500 in the pinned extract. The replay checks the first contact and the reciprocal gateway banks at these dates. Read immediately after the final retained comparison, before its next local turn. The sweep numbers label bookings and the reference measures angles in radians per booked turn. [Archived return](NEUTRAL_PARTNER_RETURN.md) · [Held bookings](NEUTRAL_AXIS_LEAKAGE.md)

The controlled preparation carries an independent stationary reference to the arriving clear two-line stock. The marked partner is separately launched in one of two conjugate orbital lines. For each booked gateway turn, use the measured geometry and count to set the supplied co-moving eigenline standards. Separate Ramsey banks read both signs of the angle against a local axial reference in each sector. Both laboratories select a terminal phase correction from these banks and from the recorded sign product and marked partner tag. Their phase calibrations are disjoint from the joint comparison draws. The two marked orbital tags have the same unit load.

The retained protocol projects onto the two signed SWAP branches at each mixed contact. Record both signs, gain of one unit at port 8, loss of one at port 9 and the outgoing partner tag before the paired phase analyzer. Its $ZZ$ records against the stationary reference also resolve the two neutral launch rates. The $XX$, $YY$ and $ZZ$ banks retain all four coincidence outcomes and a refusal bin per offered start. They contain 268,435,456 simulated draws per setting from the computed channel. A union bound covers the two Ramsey banks and all computed comparison outcomes at joint 99% confidence.

## What the rate imbalance implies for the phase

Write $g=st$ for the product of the two retained signs. The two calibrated neutral and marked line angles are denoted by $a_i,b_j$. The forward charge-and-partner rate for neutral launch $i$ is $p_i=[1+g\cos(a_i-b_j)]/4$. In the retained return the two routes into that same marked arrival differ by this calibrated angle. The conditional neutral and stationary reference pair has diagonal amplitudes of magnitudes proportional to $\sqrt{p_0}$ and $\sqrt{p_1}$. The Lean overlap bound gives

$$F\leq \tfrac12+\frac{\sqrt{p_0p_1}}{p_0+p_1} = \tfrac12(1+\sqrt{1-D^2}),\qquad
D=\frac{|p_0-p_1|}{p_0+p_1}.$$

A receiver unitary can align the two phases and attains this ceiling with exact calibration. Unequal charge rates bound the visibility on that sign product even after an arbitrary terminal unitary. The replay compares the bound computed from the two rates with the coincident phase counts. [Finite overlap and visibility identities](NeutralPartnerFidelity.lean)

| Instrument and shared record | Exact rate imbalance over the held bookings | Exact phase result |
| --- | ---: | --- |
| Retained, equal signs | 0.02938–0.17230 | Bell ceiling 0.99252–0.99978 |
| Retained, opposite signs | 0.94167–0.99291 | Bell ceiling 0.55941–0.66827 |
| Copy the intermediate route | 0 | The matching and crossed rates both give one quarter for each sign product |
| Copy the terminal neutral line | Same as retained | Fidelity one half on both sign products |
| Ordinary separate delivery | No forward exchange | No signed charge event at any tested booking |

Pooling both sign products yields a forward charge rate of one half for every pairing on the retained route. The more selective sign product acts as a filter on the neutral input, and its measured imbalance limits the remaining phase even with a separate phase correction. The prepared orbital tags and retained comparisons supply this finite test. Physical flavour needs independently identified charged partners and a source-linked native charged-current action. [Finite charged-current dictionary](../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [OPH flavour premise](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L331)

From the research root, replay the receipt and proof.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.neutral_partner_fidelity
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lean_lepton_evidence/NeutralPartnerFidelity.lean)
~~~
