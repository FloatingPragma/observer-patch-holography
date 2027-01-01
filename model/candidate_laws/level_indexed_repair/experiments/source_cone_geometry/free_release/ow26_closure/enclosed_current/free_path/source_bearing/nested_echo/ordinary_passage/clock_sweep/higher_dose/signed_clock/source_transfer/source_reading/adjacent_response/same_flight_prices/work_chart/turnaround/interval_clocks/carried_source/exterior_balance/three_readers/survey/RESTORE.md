# When can observers still read an earlier source price?

**2a and 2b · Same [three readers](README.md), two different histories.**
Observer 12 has a durable record of whether a moving unit was
withdrawn. Two preparations give identical answers to every
subsequent ordinary purchase that ignores the old pages. In a
control 12 reads its own page and sends the result. All three
readers learn it.

## Two ways to reach the same new observations

* Keep the source at 25. Observer 12 measures price two. After
  clearance buy one probe at 0.
* Withdraw the unit. Observer 12 measures price three. After
  clearance admit one new unit at 25, let it finish, then buy
  one probe at 0.

The purchase at 25 repeats the twenty missing transfers to 207.
After this replacement, the earlier compact payment words differ
only at 12 and 25. At four observers the latest reports from 25
still differ, as reconstructed from all paid contacts.

| Observer | Earlier retention | Delayed replacement |
|---|---:|---:|
| 5, 12 and 27 | 113 | 114 |
| 42 | 112 | 113 |

The 200 transfers bought at 0 give the same new payments,
receipt credits and **updated** reports in both cases. When this
purchase clears, even the outstanding four differences have
disappeared from the latest reports. The older histories remain
different. The collector also has one extra parked unit in the
second case. Its stock cannot make a payment.

## Why further purchases agree

The [native replay](restore_native.py) checks equality of all
working balances, next doors, contacts, priorities, local counts,
masks, pair pages, live reports and fields used to exchange them.
The service lane and idle status agree. The [book replay](read.py)
independently follows the report updates, including the four
differences before the last purchase. Collector stock, grant
histories, old tape bytes and old report entries are never consulted
for an ordinary payment.

Start from those equal response data. A common grant and the same
service permissions give the same next issues, receipts and new
local dates. The updates preserve equality. Induction gives the
same future responses for every finite common program in capacity
whose decisions depend only on those data and the new results.
This also covers a program that chooses each purchase after reading
the preceding response. It excludes consulting old histories or
making the apparatus depend on which preparation ran.

In the [reserved test](RESTORE_PLAN.md), **168 single purchases**
from independent copies gave the same 2,390 new receipts and
report pairs. A sequence of 32 grants at 12 also agreed. Both
service orders passed. The [archive](restore.json.gz) stores
the common continuation once after checking equality.

**Control.** On fresh copies 12 counts its issues before the
return in its actual earlier measurement. It sets one of two
message bits accordingly. In the same 32-purchase train, 14
receives the bit on its credit 161 on the second purchase.
Observer 31 learns it at 108 and 46 at 93 on the third.
The blank and marked trains have identical doors, receipt
dates and counter updates. This is an explicit communication
of the earlier observation.

## A restriction on the proposed gravity source

For a mixture giving the second history weight $p$, the price
bit known to 12 has entropy $H(p)$. At $p=1/4$ its derivative
is $\ln 3$. A fixed area or volume survey using only the later
ordinary responses has **zero** derivative, even if it pools
all new books. The entire distribution is constant. If one
identifies that bit's entropy with the complete changing bulk
entropy and such a survey with physical area at fixed volume,
the residual in $S'+\eta A'$ is exactly $\ln 3$ for any fixed gain.
The [stationarity implication](RULER.md) excludes that combination.

This does not exclude an entropy of present regional records,
an area informed by earlier history or an observer-dependent
reconstruction using additional data. In particular it compares
a restored source with earlier retention. It cannot measure the
pull of a source that remains missing.
