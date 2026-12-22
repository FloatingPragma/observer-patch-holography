# Ordinary energy on the fully echoed guide

The full native echo preserves the amount-two stock and reproduces the short calendar's phase advance per period. Its physical period includes two full dimer swaps and four shuttered waits. The lowest single mode on 23 and 45 dimers carries more ordinary cycle-averaged energy than the inherited light benchmark allows. The difference is relative to the matched vacuum on the same calendar.

Let $A$ denote the short intra-dimer layer, $D$ the native half-interlayer echo and $S$ the full dimer swap. The actual period is $SDSDA$. For each pulse, observers compare the active native energy in the one-mode and cold references. The energy is constant during that pulse. Their duration-weighted sum is also the expectation of $iU^\dagger \partial_s U$ at $s=1$, where $s$ multiplies every native pulse Hamiltonian with all dwell choices held fixed.

The two interlayer echoes contribute the integral of the ordinary ordering term. On one link, varying $s$ gives the sum of the two unequal-word diagonal derivatives from the determinant of its two-dimensional block. The corresponding sum for the equal words is from their one-dimensional phases. The difference of sums is $2Cd$ for a half-interlayer echo of active duration $d$, since both sums contain identical private-reference terms. The intervening full swaps complement each sharp dimer orientation and make these sums the relevant ones on the amount-two stock. An unpaired end rail contributes the same total phase to either orientation. The cutoff comparison includes both full swap pulses, whose exchange-energy differences are evaluated just before their respective pulses. The ordinary parent gap uses the same period on a separately isolated dimer. Its two orientation levels differ by one exchange unit during the three intra-dimer pulses and are degenerate during the private-phase waits.

| Common link duty | Dimers | Lowest phase frequency | Ordinary cycle-averaged energy | One tenth of the isolated parent gap |
| --- | ---: | ---: | ---: | ---: |
| Full | 23 | 0.00122534 | 0.61970695 | 0.09422576 |
| Full | 45 | 0.00063290 | 0.60459052 | 0.09422576 |
| Half | 23 | 0.00933364 | 0.92727241 | 0.09422576 |
| Half | 45 | 0.00923084 | 0.93124304 | 0.09422576 |

All quantities use the local exchange clock. The full-duty daughter-to-parent ratios are about 0.658 and 0.642. These exceed the inherited one-tenth benchmark and the short calendar's cutoff near 0.097 exchange units. The separate ordinary energy calculation on the short calendar gives 0.06436182 and 0.03323813, consistent with the wider archived energy intervals there.

The complete binary port operator and its native pulse derivative independently check the contact reduction at both duties on two, three and four dimers. This is a finite operator comparison of the nominated modal references. It leaves event-level energy balance, parent work attribution and the fate of any emitted product on this calendar open. [Native timing and phase protocol](PROTOCOL.md) · [Program](energy_audit.py) · [Replay receipt](energy_audit.json)

From the repository root:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  .venv/bin/python -B -W error -m \
  model.candidate_laws.interval_echo.openwave.row_20_electric.guard_echo.energy_audit
~~~
