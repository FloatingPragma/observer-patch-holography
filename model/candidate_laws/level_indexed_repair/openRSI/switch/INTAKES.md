# One date per intake leaves the three-clock bound unchanged

**2a and 2b · Bounded Level 202, q97, seed 1477.** At 5, 44 and 46, grouping arrivals removes 1,066 of the 2,314 intervals tested in the [receipt comparison](RATIOS.md). The intervals that force the bound survive. Even with a separate unit for each observer, kept fixed across releases, one of the three clocks must have a longest interval **more than $1+\sqrt3$ times its shortest**. This holds under either receiving priority at 27. Any larger cap works on both together.

| Dated interval | Gaps on eight trials | Fixed relative units | Free relative units between trials |
|---|---:|---:|---:|
| Receipt to next receipt | 2,314 | $K>1+\sqrt3$ | $K>1+2\sqrt6/3$ |
| Intake close to next close | 1,248 | $K>1+\sqrt3$ | $K>1+2\sqrt6/3$ |

## What closes an intake?

Use the [eight continuations](../../experiments/tidal_shape/loops/HIDDEN.md) after observer 18's receipt 57. Each reader starts with a resident unit. The purchase enters at the cut. Under the [service rule](../../SPEC.md) a receipt then requires an issue before the next opportunity to receive. A maximal consecutive run of receipts is one intake. Read the lifetime credit at its last entry. The [replay](intakes.py) finds these closes directly from each local journal.

| Purchase and release | Closes at 5 | At 44 | At 46 |
|---|---:|---:|---:|
| Original A | 52 | 49 | 54 |
| Original B | 54 | 52 | 54 |
| Moved A | 56 | 53 | 53 |
| Moved B | 57 | 49 | 53 |

Both priorities give the same counts. Moving the purchase transfers one unit from 46 to 14. Count only gaps between successive closes on a single trial. Keep local order and each issue before its matched receipt, with free origins on each trial. No flight time, price rule or inter-trial synchronization is assumed.

**One date is a resolution choice.** Keep all the strict comparisons, allowing distinct unreported dates inside a run. Equivalently, give all its receipts the close date and allow ties just within the run. Indeed, moving the receipts to the close preserves every incoming payment inequality. There is no intervening issue. Conversely one can separate the receipts by arbitrarily small positive amounts before the close, after the previous local entry and every contributing issue. This preserves the original priority and every close. Neither construction measures physical simultaneity.

## The limiting intervals

Write $v[j]$ for an intake closing at credit $j$. With $x,y,z$ the shortest gaps at 5, 44 and 46, let $K$ bound each reader’s longest gap divided by its shortest. The replay checks these strict chains under each priority.

* Original B gives $44[150]\prec5[254]\prec5[255]\prec46[188]\prec46[189]\prec44[151]$.
* Moved A gives $44[148]\prec46[184]\prec46[187]\prec5[256]\prec5[257]\prec5[258]\prec44[151]\prec44[152]\prec46[188]\prec46[189]\prec46[190]\prec5[259]$.

The successive endpoints at each reader in these chains span as many intake gaps as their credit differences. Original B gives $Ky>x+z$. Moved A gives $Kz>2x+y$ and $Kx>y+2z$. With $q=\min(x,z)$ these imply $Kq>2q+y$ and $Ky>2q$, hence $K>1+\sqrt3$.

**Allowing the units to change.** On moved A alone the extra enclosure gives $3Ky>3z+2x$. Thus even trial-specific floors obey $5/(3K)<y/q<K-2$ there. If ratios of floors can change by at most a factor $D\ge1$ between trials, original B requires $2/K<D(K-2)$. The [full derivation](BANDS.md) gives the sharp condition
$$
 K>1+\sqrt{1+\max\{5/3,2/D\}}.
$$
The same two meanings of floor apply here, either a positive lower endpoint for each band or the actual shortest gap per trial. The latter can change with the local process itself.

**Sharpness.** The replay checks every [endpoint construction](BANDS.md#why-the-bound-is-sharp) with the intake gaps substituted. The first gap attains its floor in each weak assignment. The additional strict assignment has first gaps 500 and all gaps between 500 and 2,514. Thus the same interpolation and positive perturbation work for every cap above the threshold, preserving the bound on relative floors.

## What two clocks can detect

For each pair keep fixed relative units. An outer span of $n$ intake gaps at reader $u$ strictly enclosing $m$ at $v$ gives $Kn\,x_u>m\,x_v$ for their minima. Multiply with the reverse enclosure. In this table each entry gives the outer credits and gap count, then the inner ones.

| Readers | First enclosure | Reverse enclosure | Exact condition |
|---|---|---|---:|
| 5 and 44 | Moved A, 44[148→151] (3) around 5[253→258] (5) | Moved A, 5[258→259] (1) around 44[151→152] (1) | $K>\sqrt{5/3}$ |
| 5 and 46 | Moved A, 5[258→259] (1) around 46[188→190] (2) | Moved A, 46[187→188] (1) around 5[256→258] (2) | $K>2$ |
| 44 and 46 | Original A, 44[140→146] (3) around 46[178→183] (4) | Moved A, 46[164→173] (6) around 44[130→137] (7) | $K>\sqrt{14}/3$ |

For sufficiency the replay checks weak dates at each boundary. In the displayed reader order the bands are $[3,\sqrt{15}]$ and $[\sqrt{15},5]$, then $[1,2]$ for both, then $[6\sqrt{14},28]$ and $[21,7\sqrt{14}]$. Adding a small positive multiple of the strict assignment preserves every lower endpoint as a bound and fits every larger cap.

Run `python3 -IBS intakes.py` here. It checks both archive hashes and all 78,080 original entries via [the order reader](ratios.py) and [exact arithmetic](bands.py). The comparisons exclude equal ticks per intake even for each pair. A proposed clock at these readers must accommodate the variation on the resolved intervals. Its physical cause and the durations themselves remain open.
