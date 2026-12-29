# Can opposite sector clocks use the same interval?

**Janus Normals · two references · 1, 2a and 2b.** A retrospective exclusion on the [reversible service](README.md) motivates a separate test. The final law remains open.

## Why the first service fails

At a fixed first signed answer $p$ the incoming first answer $v$ is independently uniform on twelve directions. Select oblique inputs and disclose only $g=\operatorname{sign}(p\cdot v)$ beyond $p$ for the reference. The five directions in each sector have mean $g p/\sqrt5$ by the pentagon symmetry. The switches depend only on independent pole orientations. In the effective qubit description the reference is
$$
 \rho_g=\tfrac12(I+g\,p\cdot\sigma/\sqrt5)
$$
with log eigenvalue ratio $L=\log((3+\sqrt5)/2)$. The modular actions in the two sectors therefore rotate about opposite directions. We use the sense in which $g=+1$ advances toward $v\times p$. These are references of a reader with partial information. Conditioning on the full input would instead give a pure state and ignoring the sector would give the identity divided by two.

At the one-turn return score $Y=t\cdot(v\times p)/s$ with $s=2/\sqrt5$. Under a common distribution of elapsed modular parameter $\tau$, independent of the final request and with the same law for both signs, the conditional means are
$$
 \mathbb E[Y\mid g]= g\,s\,\mathbb E[\sin(L\tau)]/3 .
$$
Their sum must vanish. This statement uses one distribution across the two input samples, including the first axes. If that distribution depends on $p$, its average must still agree. It assumes the same calibrated final measurement without a sector-dependent phase offset.

The [retrospective split](sectors.py) of the stored [first experiment](records.jsonl) gives the following. All intervals are simultaneous at 95 percent across the eight means under the independent draw model, with radius $\sqrt{2\log(320)/n}$. The last column rounds the lower bound down.

| Contact | Acute count | Acute Y | Obtuse count | Obtuse Y | Lower bound on sum |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20 homes | 3,014 | 0.20375 | 2,941 | 0.16757 | 0.246 |
| 8 to 0 | 2,526 | 0.17264 | 2,560 | 0.19906 | 0.236 |
| 4 to 12 | 2,461 | 0.17872 | 2,593 | 0.15829 | 0.201 |
| Others on 80 homes | 56,179 | 0.17393 | 56,325 | 0.17515 | 0.320 |

The exact rule also predicts $s\sin(\pi/5)/3$ in both sectors. This excludes the common clock account above for that service. It leaves other references and sector-dependent clocks open.

## A minimal change to test on fresh releases

**1 · Substrate.** Keep the [four services and contact structure](PLAN.md). Replace $p$ by the nearer of $p,-p$ as the axis for the signal turns only. Read $g$ once from the original pair and retain it across an intermediate measurement. The reference check in the other services still examines the actual $p$. No extra probe or question is used. This change uses a classical bit that was already available. It is a design choice.

**2a · Observer reading.** Use the [same scores](PLAN.md#2a--what-the-sender-should-get-back) expressed in the original axes. Within each sign group retain the same X and Z predictions and multiply each Y prediction by $g$. The one-turn prediction corresponds to a common modular interval $\pi/(5L)$ up to full cycles. Forward composition doubles the phase. Reversal undoes the active turn. Reading the signal halfway reduces contrast. This tests the channel before the terminal measurement. It does not assert that resets are free modular evolution.

The sign is necessary information for this proposal. For a fixed $p$ the antipodal inputs $v,-v$ with $p\cdot v>0$ would acquire a nonzero average $\sin(\pi/5)(v\times p)$. The equiprobable pair $p,-p$ would retain zero average. Both mixtures start at the same maximally mixed qubit. A channel on that qubit alone cannot account for both outputs. A reader retaining the sign has two blocks, one per sector. It may rotate each block conditionally without changing the classical record.

**2b · Return to the sender.** Reserve 2,048 complete 20-home releases starting at 50,600,000 and 12,288 complete 80-home releases starting at 50,700,000. Use exactly the [same panels](PLAN.md#2b--predictions-across-readers) including each named contact. Keep aligned pairs in the book and omit them only for the oblique axes. With independent preparations, cover 192 component means (four panels, four settings, two input signs, two replies, three axes) by half-width $\sqrt{2\log(7680)/n}$. Check for wrong returns on the two certain axes using the nearer reference. Test the original fixed-hand and the equal mixture predictions against the one-turn Y intervals separately. Verify all releases against an independent Python settlement and require complete delivery. No new data are used to set a phase, choose a sign or change the allowed errors.
