# Can the same work pay for repair and motion?

**Give observer 16 one reversible way to store what a link releases. Let either neighbour draw on it.** On the 12–16–0 path this gives a test with an empty store at launch. A repair can pay for a later move. Withdrawing its proceeds suppresses the move. Copying the amount leaves that particular move possible but changes another reading of the same three observers.

[Rule and proof](PROOF.md) · [Predictions](result.json) · [Absolute starting fields](SOURCE.md) · [Funding](budget.py) · [Five-level response](CODE.md) · [Registered v4](../../SPEC.md)

This is a proposed change to the [release experiment](../release/README.md). The archive supplies contacts and priorities. All flight probabilities below are predictions on fresh preparations. Neither the parent law nor the registered v4 has this store. No row grade changes.

## What the observers would see

At 16 prepare a double. Leave 0 and 12 vacant. The participants agree on opposite readings of each link. The readings from 16 to 12 and from 0 to 16 are 0 and 3 in electric thirds. Three fixed exterior colours balance the negative source. Use A for 16–12, B for 0–16, with priorities 6 and 25. A is tried first. It would need nine units and the store is empty. It leaves the stocks available. On B the repair goes ahead. On one of its two equally likely alternatives the reading drops from 3 to 0 and the store gains nine.

Release the two singles. Count one A visit and one B visit on matched continuing records from that release. On the earning alternative the neutral upper can move from 16 to 12, leaving room for the lower to come back from 0 to 16. That last move needs all nine. Each of the two moves has probability one half on this route. No other route gives this particular final report.

| Intervention immediately after repair | Vacancy at 0, upper at 12, lower at 16 | Upper at 0, vacancy at 12, lower at 16 |
| --- | ---: | ---: |
| Keep the store coherent | 1/8 | 1/8 |
| Copy its level to an unread pointer | 1/8 | 3/8 |
| Transfer its contents to a fresh empty store and keep that store aside | 0 | 1/4 |

The first column tests whether the energy is available. The second also detects the loss of interference. All launches count. With absolute error below 1/16 on each probability the first column separates copying from withdrawal. This is a resolution target. No precision for an actual apparatus is assumed.

**Can payment cross to the other contact?** Give 0 a colour, 12 an upper and 16 a lower. Use the same two starting link readings and an empty store. Two exterior colours balance this preparation. On A the first attempt needs nine and fails. On B a move changes 3 to −1, releasing eight. On A the colour can now reach 12 at a cost of one, leaving seven. Its probability at count three is **1/4**. Withdraw at count two and the probability becomes **zero**. No location is read before the terminal comparison. [Calculations and controls](study.py)

## Why the unit is measurable in the trial

One unit is 1/18 in the [electric work calibration](../../../reciprocal_seam/openwave/row_23/closed_price/README.md). A separate receiver can check it by taking its own field from zero to one. A receiver moving from −1 to 3 draws eight. Give the nine from the first repair to three independently held receivers in order, asking for eight, one and one. On the earning arm the first two move and the last stays put. On the other arm none move. The inverse operations can give the energy back. [Receiver tests](receiver.py)

The converse matters. On a balanced copy of the Level 3 bridge 1049–726 the original small-side charges require **27** for an opening. A fixed nine per double fails. Three separately prepared donors each reducing the magnitude of their field from three to zero can supply the 27 by ordinary exchanges. Two donors fail. The donors are supplied. No archive shows them delivering this energy. [All 302 openings and the 12 bridge tests](SOURCE.md) · [Exact source bounds](PROOF.md#where-can-the-initial-energy-come-from)

## What the change preserves and costs

* On the original launch from 12 every funded exchange preserves the odd sign of the pair when the observers bring the reserve and electric readings back together. This holds at every count. At count four the partners are adjacent with probability only 3/8. The sign does not establish a bound object.
* With the original held reference and its phase correction, the funded crossing reproduces all [904,320 calibrated detector probabilities](CODE.md). The joint rank is twelve. Copying the amount on arrival leaves rank eight. This protects one code and detector. It gives no new derivation of the gauge group.
* The field can veto a transfer. Once fully funded, an isolated transfer has probability one after two visits. The continuous dependence on the starting field in [registered v4](../../SPEC.md#three-terminal-comparisons) disappears on such pairs. This is a distinguishing prediction and a cost of the change.
* The rule supplies a consistent **electric transfer** account. The work of preparing the first donor, the cost of the controller and the physical identity of the register remain independent questions. A fixed total on one tree can be simulated simply by limiting which electric readings are affordable. Separate receiver and phase tests are essential.

The most discriminating next comparison is to prepare the donor and receiver independently, isolate the register between them, and check the controller's return against an independent clock and work standard. If the transfer fails on the independently prepared receiver, the three-holder calculation alone cannot establish a portable energy.

## Reproduce

The [receipt](result.json) pins the Level 1 source of release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The [source check](source_check.py) pins all four manifests and archives. Omit `--mounted` to use the deposited files alone. Run from the research root.

    p=model/candidate_laws/reciprocal_seam_v4/research/work
    m=model.candidate_laws.reciprocal_seam_v4.research.work
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m "$m.code_check"
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$p"
    (cd Lean && lake env lean -DwarningAsError=true "../$p/Work.lean")
    (cd Lean && lake env lean -DwarningAsError=true "../$p/Budget.lean")
