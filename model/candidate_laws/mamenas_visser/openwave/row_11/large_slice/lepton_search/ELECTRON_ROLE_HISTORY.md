# Does the X tag remain the terminal charged daughter?

At row 6,396,870, port 8, the first shared booking ranks the three local orbital tags X, Y, Z in that order, with X terminal. We repeated the same comparison on the original receiver’s later history. Across sweeps 501–1,000 it put **X first on 114 dates, Y on 25 and Z on 48**. On the other **313** dates the three directed comparisons gave no strict order. Giving every late date equal weight produces a cycle. The proposed fixed X label consequently fails this particular daughter-order test. [Tables and first held examples](electron-role-history.json) · [First-booking enrollment](SINGLETON_ROLES.md)

| Diagnostic dates | X terminal | Y terminal | Z terminal | No strict order |
| --- | ---: | ---: | ---: | ---: |
| First booking | 1 | 0 | 0 | 0 |
| Sweeps 2–500 | 123 | 12 | 62 | 302 |
| Sweeps 501–1,000 | 114 | 25 | 48 | 313 |
| Same late dates, donor detector alone | 67 | 33 | 74 | 326 |

At each date, start from the archived evolution of the marked source and its marked peer at 6,396,871/10. In three separate diagnostic repetitions, prepare X, Y or Z in the same donor axes at the start of that sweep. Internal comparisons touching the donor’s only mark see an opposite sector, so the resulting internal bank and the rotations before the joint booking apply to all three launches. At the shared booking, integrate over each launch’s own eight-shot count distribution. Read the three donor tags and an ordinary click on the peer in the same trial. Keep every original launch in its column denominator. A table entry is the probability of that joint outcome. Only the reference trajectory continues to the next date. The archive contains neither the Y/Z relaunches nor this extra three-tag polarimeter. [Executable](electron_role_history.py) · [Native readout and source custody](SHARED_SPECTATORS.md)

The finite ordering theorem identifies the terminal role when all three directional excesses specify an order. With the same axes, the first held X, Z and Y examples occur at sweeps 502, 507 and 548. The pooled late probabilities instead give excess X→Y of 0.01821, Y→Z of 0.02959 and Z→X of 0.04982 per original start. These are probabilities of the declared finite instrument, evaluated with threshold $10^{-10}$ for ordering. They give neither a count of spontaneous decays nor a measurement of neutral daughter energies. A distributed charged carrier can retain its physical identity while its orbital orientation changes. [Finite three-role implication](../../../observer_metrology/electron_roles/DaughterOrder.lean) · [Charged daughter and neutral-energy premises](../../../observer_metrology/electron_roles/README.md)

The reference replay matched 1,464 distinct original sign bits at three dated sweeps and 240 terminal bits at five dated sweeps. It also reproduced the independently deposited first-booking three-tag table. From RER, run `.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.electron_role_history`.
