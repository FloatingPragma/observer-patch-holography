# When does H hear back, and how much arrived at F?

**2a and 2b · Two bounded Level 202 placements.** With every entry at F hidden, P and Y predict which of H's P receipts will carry Y's reply. All **290** returns agree, including **33** that take an extra contact. On the second placement the same observers recover the extra input at F exactly in 133 intervals. They need neither the extra payer's book nor a choice of physical clock rate.

[Original apparatus](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/COUNTS.md) · [Changed supplies](PLAN.md) · [Reserved return test](RESERVE.md)

## Which reading?

H counts payments received from P. P numbers its own intake groups by the single payment from H in each. P and H start with 321 units, enough to pay all three doors through these comparisons even without income. Each receives one payment from the other per group. Y hears only from F and pays F on every third receipt, with the first one set by its starting door. F has three possible payers, P, D and Y. It starts with one unit, receives from P in every group here, and spends the entire new intake through its rotating doors before the next intake.

When Y pays F after its receipt k, read the H mark Y had just learned. H counts **t** P payments through that earlier mark. The pulse came via P and F. F paid Y in group **j = t + 1**. This matching follows from the [saturated contacts](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/COUNTS.md#travel) and is checked against the directed ordinals in these openings. Y returns its news to F in group j + 1.

**Prediction with F hidden.** Ask P whether F paid it in its intake t + 2. If yes, H should first hear k **from P** on contact t + 3. Otherwise predict t + 4. At j + 1 the P and Y inputs to F already buy two successive issues. If P is skipped, it must be next and the regular input buys that issue. Y cannot have sent a newer answer by then. P passes the news on its next turn. Other routes have to leave F through D and cannot reach P sooner on these contacts. We check first receipt through P separately from first receipt by any route.

| P, H | Three contacts | Four contacts | Extra inputs recovered exactly |
|---|---:|---:|---:|
| 662994, 662999 | 145 | 0 | 112 of 133 exact, 21 off by one |
| 1728332, 1728345 | 112 | 33 | 133 of 133 with the endpoint correction |

These are all replies with t from 24 through 82 on [24 reserved openings](reserve.json.gz). The [forecast](reserve.py) reads P's and Y's payments, H's payer sequence and the outward H marks. It receives no F record or returning mark. The check then reveals those records. Always predicting three would miss all 33 late returns. Counting a different channel can change the answer. In the [earlier series](books.json.gz) **six** marks reached H through 1728322 just before P reported them. H had counted three P contacts. The next P receipt made four. The replay checks what P carried before H takes the maximum of its reports. The [independent route audit](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/first_route/README.md) finds five more such cases in the reserved series. Swapping two inlet priorities at H changes which door reports first in all eleven and preserves the first H receipt number.

## Count an unseen input

Let L be the difference of the earlier H counts t at two successive replies. Count D payments into F after the first paying group through the second. Let b be the number of further payments F made in the same group after paying Y. On the reported receipts it is zero or one. These groups receive no return from Y since Y paid a different door on the previous receipt.

Between the two payments to Y there are three more Y receipts, so F turns three times. From the end of one paying group to the end of the next it spends $9+b_1-b_0$ units. It receives L from P and one from Y. Thus the number from D is

$$
 D_{01}=8-L+b_1-b_0 .
$$

Over m successive intervals use $8m-L$ with L spanning the whole stretch. All intermediate corrections cancel. The maximum error without the bits remains **one payment**.

* On the second placement F's cyclic order starting at Y is Y, P, D. P hears from F in group t + 1 exactly when b is one. This is the correction used in the reserved test, including all 12 whole stretches.
* On the first placement the order is Y, D, P. The same test at P would read a different door. The uncorrected estimate misses 21 intervals and five of 12 whole stretches, always by one.
* With F's outgoing bit available on both placements, the [prior test](read.py) recovered all **218** intervals and all **18** whole stretches across 236 returns. Omitting it missed 31 intervals. Both signs of the error occur. These counts share endpoints and histories.

## Why a single echo is ambiguous

The original X and Y comparisons were registered on separate copies with identical payments. On H's P count every one of 144 returns takes three contacts. Sixteen pairs even match both exact H receipt numbers. In all 14 intervals between successive matches the two-input branch reports once more and the one-input branch stays silent. Another discriminator is the spacing of the last two outward marks at the leaf. It is three on all 48 steady single-input reports and one or two on all 96 steady double-input reports. The six steady double-input openings of the changed-supply test give the latter spacing on all 96 reports, including two repeats of the old opening.

For these last two leaf receipts neither paying group has leaf income, and there is no intervening leaf payment back. Three issues separate the payments, up to the change in the end bits. With one regular input both bits vanish. With two the required number of groups is one or two. Intermittent D payments remove that classification. This is a calibration of counts on a specified apparatus. It does not establish a proper duration, distance, particle energy or gravitational delay.

Run **python3 -IBS read.py** and **python3 -IBS reserve.py** here. Both replay the full journals through rest and check the passive marks. With the native dependencies **python3 -IB acquire.py** regenerates both archives under both traversal orders. The [acquisition](acquire.py) uses the same width-five collar and contact priorities as the original comparison.
