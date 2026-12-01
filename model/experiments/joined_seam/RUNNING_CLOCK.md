# A carried hand that advances during a joined exchange

An observer at the receiving port can read the hand and then compare the arriving five-level code with its held reference. A single joined gateway crossing transfers both records with unit probability at exchange exposure $\pi$. The carried hand advances during the crossing. Holding the hand generator at zero gives the same arrival and code-reference outcomes and a different pair of clock quadratures.

The clock generator is a declared addition to the joined seam. Its rate comes from one calibrated Mamenas–Visser turn. The seven-level construction supplies a separate control whose spatial hand travels as a stored phase during the routed swap word. [Joined spatial hand](CURRENT_EPOCH.md#keep-the-clock-independent-of-the-current-being-measured) · [Mamenas–Visser seam hand](../../candidate_laws/mamenas_visser/SPEC.md#time-read-from-local-seam-completions)

## Declared clock and exchange

Use the joined seven-level port with a two-level neutral factor on every slot. Thus a port has fourteen levels and the collar retains eleven. The blank-to-written isometry is the joined write on stock and collar tensored with the identity on the hands. The written reversal is the joined reversal tensored with the hand swap. The replay checks all 196 blank columns. It checks disjoint supports, normalization and the two identities $RW=WS_{\mathrm{full}}$ and $D^2W=W(n_a-n_b)^2$. This gives the lifted blank exchange term

$$
H_0=\tfrac12(I-S_{\mathrm{full}})+8(n_a-n_b)^2.
$$

The full swap exchanges the hand with the original stock. It acts as $e^{-i\pi H_0}$ on every blank column. A port turn acts on the stock and as the identity on the hand. For the running arm put $K=cY$ on each hand, where $Y$ is the Pauli matrix. The identical local terms commute with every full-stock swap through $K_a+K_b$, and with write, contrast and stock controls. Thus the hand advances for the same elapsed parameter during a dwell, idle interval or sequence with another accepted contact. This arm supplies the calibration and continuous on-site term as part of the construction. The result gives a transport-compatible material clock under that Hamiltonian.

For its rate take the first triplet of the registered $Q_p=0$ Mamenas–Visser turn on canonical cell seam $(0,1)$ at held contrast $s=1$. The norm of the rotation vector at source scale $\theta=\pi/5$ gives the angle $\gamma$. The exact canonical frame gives

$$
c=\gamma/\pi=\frac{5+\sqrt5}{40}.
$$

This uses a basis of the native transverse rotation plane and the declared exposure identification of one such calibration with one joined $\pi$ interval. The hand runs continuously at this fixed setting. Its recurrence and timing use the joined hand rule. Physical transfer of the source calibration to an unrestricted gateway experiment needs a separate comparison.

## What the observers record

Prepare one occupied launch port and a vacant receiving port. The occupied stock has a maximally entangled five-level reference. Prepare the transported hand in the positive $Z$ state. Take independent cohorts for terminal $Z$ and $X$ hand analyzers. Retain both outcomes, the occupied address and the match or complement of the reference projector. The held readers share the stated reference axes. The observed hand means at exposure $t$ are $(\cos(2ct),\sin(2ct))$.

| Preparation and booking | Arrival probability | Hand phase in the two quadratures | Reference match |
| --- | ---: | ---: | ---: |
| One running gateway dwell | 1 | $2c\pi$ | 1 |
| One parked-hand gateway dwell | 1 | 0 | 1 |
| One stationary wait at equal exposure | 0 | $2c\pi$ | 1 |
| Stop the running dwell at the halfway exposure | 1/2 | $c\pi$ | 1 at either address |
| Eighty-four running contacts of the two-cell gateway word | 1 | $168c\pi$ | 1 |

At the halfway read the stock can be read at either address. The hand and reference conditional records are identical at the two addresses. This follows from the commuting-factor formula at every $t$ on the isolated one-load seam, where the two address probabilities are $\cos^2(t/2)$ and $\sin^2(t/2)$. The two-cell word also preserves the same gauge-neutral hand under each successive exchange. The observer infers time from its phase on an interval with resolved winding. The receipt stores the phase together with the exposure metadata, including for the many-turn route.

A relative central turn on the arriving code gives $1/25$ for the original reference projector and 1 for the projector matched to the turn. An independent code replacement gives $1/25$ on the matched projector. On all these held circuits the hand outcomes are unchanged. Conditional agreement of the clock record is compatible with an independently resolvable code turn. A supplied independent control of the hand at the same elapsed record would add a separate visible direction, which the running arm does not admit.

## Matching the clock on the two-bank comparison

In the ten-contact comparison at signed angle $\pi/2$, a negative contact is booked as $3\pi/2$ of positive exposure. The idle arm uses five $\pi/2$ dwells and five $3\pi/2$ dwells. The compared arm exchanges one duration from each bank. Both schedules have elapsed exposure $10\pi$ and the same hand phase $(5+\sqrt5)\pi/2$. This equality is valid on every terminal history if the material operations leave the hands in the same product state. The exact hand factor is independent of the accepted code branch under this premise.

Prepare equal hands on all active stocks, including the temporary stocks required by ordered pair services. With the same preparation and advance, each hand swap is the identity on their common product. Fresh auxiliary hands with a different phase can instead tag the order branches. A quarter-contact control retains the two stock orders and reads the probability of the positive phase quadrature after tracing the hands. That outcome has weight $(1+|\langle h,k\rangle|^2)/2$ for the two hand preparations $h,k$. The replay checks weights 1, $3/4$ and $1/2$ for equal, half-overlapping and orthogonal hand preparations. Matched elapsed records and synchronized auxiliary hands are separate preparation facts.

Replay from the RER root with the standard model tree on the Python path.

    python3 -B -m model.experiments.joined_seam.running_clock --check

[Exact joint records](running_clock_records.json) · [Replay and finite checks](running_clock.py)
