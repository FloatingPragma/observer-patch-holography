# When the first pulse changes what the second detector counts

At opening 15 each source alone pays the left collector. After one pulse has cleared, the other pays the right collector. **Preparing just the two output stations' ready doors as the first pulse left them reproduces that change on a fresh, single release.** At opening 0 on the primary analyzer the effect requires both those doors and the rest of the apparatus on the four tested preparations. A different analyzer lets the rest of the apparatus alone suffice there. These are measurements on the same prepared Level 202 exchange instrument. [Registered forecast](PLAN.md) · [88 new sets of books](books.json.gz) · [Results](readings.json)

## What the output observers counted

Left and right are registered debits of 1301 and 1311 on their physical sides facing collector 653. Each can record two different tickets. For each opening, call the port that neither single release reaches the *other port*. The counts below were reconstructed from the [64 primary exposures](../books.json.gz) and [20 held exposures](../held-books.json.gz). They hold separately for simultaneous, intermediate and fully separated releases, and across the marker choices enrolled for that analyzer. The held analyzer turns one ready door at 1285. It uses distinct source marks.

| Opening | A alone | B alone | Other port | Primary pair count there | Held pair count there |
| --- | --- | --- | --- | ---: | ---: |
| 42 | L | L | R | 0 | 0 |
| 2  | R | R | L | 0 | 1 |
| 15 | L | L | R | 1 | 1 |
| 0  | R | R | L | 1 | 1 |

With openings selected or recorded, the mean count in their respective other ports is **1/2** on the primary analyzer and **3/4** on the held analyzer. With the settings hidden, a fixed physical port gives a different comparison. Equal enrollment gives two single-source mean vectors whose sum is (1,1) on both analyzers. The two-source means are **(1,1) on the primary analyzer and (5/4,3/4) on the held analyzer**. Thus the held analyzer's excess of 1/4 on the fixed left port remains observable when the setting is hidden. The primary effects cancel in that average.

In a fixed, passive linear optical comparison with linear number detection, write the mean count in one port as \(\mathrm{tr}(E\Gamma)\), where \(E\) is its one-particle response and \(\Gamma\) is the incident one-particle density matrix, normalized to the mean number supplied. If the independent pair has \(\Gamma_{AB}=\Gamma_A+\Gamma_B\), its mean is the sum of the two single-source means. Exchange correlations can change the pair distribution while preserving this equality. A common independent mixture of settings, hidden linear modes or fixed linear losses preserves the argument. On the measured preparations, the conditional table and the held pooled reading violate that prediction. Source changes, retained apparatus memory and number-dependent response can break its premises. These fractions are exact for the stated native enrollment. A finite stochastic laboratory sample would require its own uncertainty analysis.

There is also a limitation on a phase measurement with this particular port. If A and B represent the two orthogonal sharp states of a one-particle input span, the other-port effect has expectation zero on both. Positivity gives \(E^{1/2}|A\rangle=E^{1/2}|B\rangle=0\), so every relative-phase superposition within that span also has zero probability there for the same setting. A coherent preparation or a phase-sensitive analyzer was not realized in these runs.

## Which hands suffice?

After the first pulse is fully absorbed, all working registers again hold one resident. Its archived local debits give the exact advance modulo three of every ready door. On a fresh bank we independently set the two output stations' hands and all other hands to their original or advanced settings, keep the opening stocks and marks fixed, then release only the second pulse. The group of other hands includes the mixing station and both sources. The entries give the observed output port of that **one** release. Both source orders give the same table.

| Analyzer | Opening | All original | Output hands advanced | Other hands advanced | All advanced |
| --- | --- | --- | --- | --- | --- |
| Primary | 42 | L | L | L | L |
| Primary | 2 | R | R | R | R |
| Primary | 15 | L | R | L | R |
| Primary | 0 | R | R | R | L |
| Held | 42 | L | L | L | L |
| Held | 2 | R | R | R | L |
| Held | 15 | L | R | L | R |
| Held | 0 | R | R | L | L |

The 64 single-pulse settings are accompanied by 16 uninterrupted two-pulse runs and eight unfunded controls. Every all-original trial reproduced the corresponding archived single, including its marks. In either source order the all-advanced trial reproduced **every mechanical issue and receipt at every visited register** on the second leg of the uninterrupted run. All eight primary matches also reproduced the complete blank words. Each of the eight held runs retained a different marking history after its genuine first pulse, while paying along the same contacts as its fresh preset. The honest B-then-A runs reproduce the earlier serial archives byte for byte. All unfunded openings stayed silent.

There is a source-side qualification on opening 2. Releasing A first visits the still-unfunded B source at 1689 and turns its ready door once on both analyzers. B's subsequent grant can therefore leave through a different side. Releasing B first leaves A untouched on all openings. The table puts the change for each tested preparation in the paying apparatus and shows which group of hands suffices. It does not identify a driven response as an intrinsic photon interaction.

All paid contacts end on physical Level 202 neighbors or on the stated collector. No exterior working register can launch a payment from the parked opening. Each full history was reproduced on collars of radii 12 and 13. From this directory run `python3 -B native.py` for acquisition and `python3 -I -S -B score.py` for the standard-library reader. [Native acquisition](native.py) · [Bilateral replay and mean counts](score.py) · [Original exchange comparison](../README.md)
