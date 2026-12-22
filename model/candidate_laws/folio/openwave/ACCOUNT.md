# Does a slower clock change the amount paid?

**One unit of balance moves at each payment. Can the amount of some other
conserved quantity vary with the payer's clock?** For the [single release](RELEASE.md)
on Folio, every additive account based on local balances and prior payment
counts gives the same amount on every transfer, up to a choice of units.
The result also allows each holder's own masks and ticket names. In one
delivered history, weighting the unit by the holder's clock level breaks
conservation on 13 of 39 payments.

[Rule](../SPEC.md) · [Checker](account.py) · [Controls](test_account.py)

## 2a · A return to the same holder

Use the first arm of the [archived comparison](contact.json.gz), seed
202612220042. On the twenty-home sphere start with a surplus at home 0
tab 6, a deficit at home 0 tab 10 and zero elsewhere. Homes 0 and 19
receive the same reports. Match the two copies of each payment and follow
the only surplus to absorption. A holder's address is twelve times its
home number plus its tab. Its rank $k$ counts earlier payments it made.
The visit includes every attempt through payment.

| Payment | From | To | Sender rank | Attempts with first two yeses | All attempts |
|---|---:|---:|---:|---:|---:|
| 32 | 44 | 105 | 0 | 1 | 1 |
| 33 | 105 | 44 | 0 | 1 | 1 |
| 34 | 44 | 31 | 1 | 2 | 2 |
| 35 | 31 | 55 | 0 | 1 | 1 |

Holder 44 first paid on one word. On its return it recorded masks 11
and 15. Holder 31 then paid on its first word. Try the value
$b(1+k/144)$ for balance $b$, using the [clock level](../GEOMETRY.md).
At payment 34 the payer loses $145/144$ and the recipient gains 1.
Payment 33 has the opposite mismatch. Comparing just the start and
finish would miss both. This is a retrospective check of local balances.
The payment numbers follow the moving unit and give no elapsed time.

## 1 · Which accounts conserve the amount?

Allow a different real function $F_i(b,k)$ at every holder. Require the
sum to be unchanged at **each payment on every possible history** of
this opening under independent draws. No restriction on linearity or
sign is needed. Write

$$
 a_i(k)=F_i(1,k)-F_i(0,k+1),\qquad
 d_j(l)=F_j(1,l)-F_j(0,l).
$$

For a payment $i\to j$ to an empty holder, only these two accounts
change. Therefore $a_i(k)=d_j(l)$. Every finite walk avoiding the
deficit has positive probability. There is only one eligible holder
and every attempt has positive probability of paying any given neighbour.

* Remove the deficit. The remaining 239 holders are connected, so each
  can be reached for the first time along a simple path. At holder $i$
  pick two different remaining neighbours $j,w$. Compare paying $j$
  immediately with making $r$ trips $i\to w\to i$ first. The receiving
  rank at $j$ is unchanged. Both sender losses equal the same gain,
  giving $a_i(0)=a_i(r)$ for every $r$. More generally, allowing an
  absolute error $e$ per payment gives
  $|a_i(k+r)-a_i(k)|\le 2e$ from any starting rank $k$. Only the
  two final payments enter this bound.
* Every remaining edge $i,z$ has a common neighbour $j$ away from
  the deficit. Compare $i\to j$ with $i\to z\to j$. Again the receiving
  rank is unchanged. The two sender amounts must agree. Connectivity
  gives one constant for all senders. The final payment into the
  deficit has the same sender loss, fixing the gain there too.

The [graph check](account.py) verifies at least eleven remaining choices
per holder and at least two common neighbours on each of the 1,428 edges.
The proof covers arbitrarily many returns. The single receipt illustrates
the comparison.

**Allowing clock records.** At any completed payment fix the whole route
so far. Vary one holder's own permitted masks and ticket names, leaving
all other holders' draws unchanged. Both finite histories have positive
support. The same holder pays on each visit because refusals leave
eligibility unchanged. If the accounts also use their own ordered
lists of masks and names, only that holder's account can differ. Exact
conservation from the same opening makes the two values equal. The
available lists depend only on rank, so the preceding proof applies.
Accounts using partner data, routing labels or shared versions lie
outside this argument. The error bound above applies to balance and
rank alone.

**Why the contacts matter.** As a mathematical control replace the graph
by a square with a deficit on a leaf. Colour adjacent holders with
opposite signs $s_i$. The account
$F_i(b,k)=(2-s_i)b-2s_i k$ conserves the sum, yet the paid amount
$2+s_i$ alternates between 1 and 3. The [test](test_account.py) checks
this change of graph separately from Folio.

## 2b · What could still weigh differently?

A clock difference between two holders can measure different local
waiting costs. Interpreting it as the conserved amount carried by this
payment would require an account outside the class above. Energy stored
on contacts, collective responses and work exchanged with another
system remain possible. Neither a physical energy unit nor a gravitational
coupling follows. A gravity test still needs to identify the same measured
source in a prediction for motion or signal returns. The final OPH law
remains open.

~~~sh
python -B -m model.candidate_laws.folio.openwave.account
python -B -m pytest -q model/candidate_laws/folio/openwave/test_account.py
~~~
