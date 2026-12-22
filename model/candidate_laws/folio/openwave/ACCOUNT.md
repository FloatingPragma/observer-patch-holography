# Does a slower clock change the amount paid?

**One unit of balance moves at each payment. Can the amount of some other
conserved quantity vary with the payer's clock?** For the [single release](RELEASE.md)
on Folio, every additive account based on local balances and prior payment
counts gives the same amount on every transfer, up to a choice of units.
The result also allows each holder's own masks and ticket names. In one
delivered history, weighting the unit by the holder's clock level breaks
conservation on 13 of 39 payments.

What if neighbouring clocks also store energy? With one store per contact
depending on the two balances and ranks, exact conservation forces its
value on a pair of empty holders to split into two local contributions.
A four-way comparison tests this restriction on the same release.

**A different reading survives in the mean.** The total squared
difference of payment counts across all contacts, divided by two,
has predicted mean six times the mean number of payments at absorption.
On 256 [earlier releases](release.json) the difference from this prediction
is −3.17 model standard errors. The [comparison below](#a-check-at-absorption)
keeps every release. A [fresh sample and a multiple-unit test](BALANCES.md)
check the prediction separately. The fresh mean differs from the
prediction by +0.86 model standard errors.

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

## 2a · Energy across all contacts at one cut

Suppose the total at a completed payment is

$$
 T=\sum_i F_i(b_i,k_i)+\sum_{\{i,j\}}\Phi_{ij}(b_i,k_i,b_j,k_j).
$$

Include each of the 1,440 contacts once, combining any endpoint shares.
The observers reconstruct the cut by following the sole surplus through
the named receipt. The test asks whether this total stays constant
after each payment, allowing arbitrary functions on individual contacts.

Follow the archive up to the arrival at 44 just before payment 32.
Optionally take the excursion $44\to105\to44$ (switch $x$), pay 31,
optionally take $31\to7\to31$ (switch $y$), then pay 55. The archive
has $(x,y)=(1,0)$. The other three are positive-probability continuations
under the same rule. They supply a finite test of a universal claim.

At the cut just after 55 receives the unit, all four excursion holders
are empty. Only the ranks at 44 and 105 vary with $x$, and only those at
31 and 7 vary with $y$. There is exactly one contact between these groups,
44–31. In the difference

$$
 D=T_{11}-T_{10}-T_{01}+T_{00},
$$

every term cancels except the mixed difference of that one contact.
Conservation requires $D=0$ since the four totals share an opening.
Even allowing error $e$ per payment gives $|D|\le8e$. At fixed $x$ the
two paths agree through arrival at 31. Only one and three further
payments enter the difference for that $x$.

Write $a,b$ for the two levels $1+k/144$. Each changes from
$p=145/144$ to $q=146/144$. Set $s=\log(q/p)$. The [checker](account.py)
sums each proposed formula across the entire graph at each cut and
compares the result with the isolated difference below.

| Proposed contact value | Exact $D$ | Approximate $10^5D$ |
|---|---:|---:|
| $a\log(a/b)-a+b$ | $-s/144$ | −4.77283284 |
| $(a-b)\log(a/b)/2$ | $-s/144$ | −4.77283284 |
| $2(\sqrt a-\sqrt b)^2$ | $-4(\sqrt q-\sqrt p)^2$ | −4.77282814 |
| $(\log a-\log b)^2/2$ | $-s^2$ | −4.72364697 |

For the directed value, take the lower address first. Reversing it on
44–31 gives the same $D$. All four results are strictly negative by
monotonicity. Splitting the value between endpoints leaves the sum
unchanged. Counting both shares at full price doubles $D$. No nonzero
common conversion to physical units makes it vanish. The test cannot
select a split of a fixed total.

### Every contact away from the deficit

The same cancellation works at **every pair of reachable empty ranks**
on every contact $i$–$z$ away from the deficit. The [graph check](account.py)
finds at least 56 triples $(j,u,v)$ per contact with the following properties.

1. A path takes the unit from 6 to a common neighbour $j$ without
   visiting $i$ or $z$. If 6 is one endpoint, use the direct step to
   $j$ instead. This gives rank 1 at the source, the least possible
   when it is empty. Other endpoint ranks start at zero.
2. All four distinct holders $i,u,z,v$ are neighbours of $j$. The
   only contact from $\{i,u\}$ to $\{z,v\}$ is $i$–$z$. None of these
   holders or $j$ is the deficit.

First make as many trips from $j$ to $i$ and back, and to $z$ and
back, as needed to reach the desired ranks. Then take two further
round trips, choosing $i$ or $u$ on the first and $z$ or $v$ on the
second. All four paths add two to the rank at $j$ and end with the
unit there. The mixed difference again isolates $i$–$z$. Its vanishing
on each unit square implies, by summing over a rectangle from the
least ranks, that

$$
 \Phi_{iz}(0,k,0,l)=f_{iz}(k)+g_{iz}(l).
$$

For stores using only ranks, these terms can be absorbed into the local
accounts. The deficit's rank stays zero. The only cut at source rank
zero is the opening, whose value can be included at the source.
The preceding constant-payment result then applies to the combined
accounts.

## 2a · What if only the conditional mean is conserved?

Keep $F_i(b,k)$ and allow contact stores $\Phi_{ij}(k_i,k_j)$ of
the two ranks alone. Ask for zero mean change of the total at the
next payment, **given any admissible paid history**. At the active
holder $i$, write $\Delta_i$ for an increment of its rank by one.
Only its rank advances. Each neighbour has chance $1/12$ of receiving
the unit. Thus

$$
 a_i(k_i)=\sum_{j\sim i}
 \left(\Delta_i\Phi_{ij}(k_i,k_j)+\frac{d_j(k_j)}{12}\right).
$$

Use the gain from $-1$ to 0 for the deficit. For a live edge $i$–$z$,
reach the common hub above and prepare the desired two ranks there.
Choose one round trip via $z$ or $v$, then pay $i$ in both cases.
Holder $v$ lies outside the neighbourhood of $i$. The hub makes two
payments either way. Among the neighbours in this equation only the
rank of $z$ changes. Subtract the equations. Now exchange the roles,
using the trip via $i$ or $u$ before paying $z$. This gives

$$
 \Delta_i\Delta_z\Phi_{iz} =
 -\frac{\Delta d_z(k_z)}{12}
 =-\frac{\Delta d_i(k_i)}{12}.
$$

The two ranks vary independently from their least empty values.
The mixed difference must therefore be a constant, the same on every
live edge by connectivity. The table's four functions all have mixed
differences tending to zero at high equal levels, yet strictly negative
at the displayed levels. This excludes each under the weaker condition
as well. For example, the directed value gives
$-\log(1+1/(144+k_z))/144$ when the second argument is at $z$.

Up to single-holder terms and a common multiplier, the only remaining
rank interaction is a squared difference. Indeed
$(k_i-k_j)^2/2$ has mixed difference $-1$, and subtracting the matching
multiple leaves zero mixed difference. The deficit and the initial
source rank are handled as before. This argument leaves contact values
depending on balances, past routes or additional measurements outside
the conditional test.

### A check at absorption

Let $t$ count completed payments along the chain, and $K$ be the rank
of the current holder, zero at absorption. Both are reconstructed
from receipts. Define

$$
 S=\tfrac12\sum_{\{i,j\}}(k_i-k_j)^2,\qquad
 M=S-6t+12K.
$$

At $i\to j$ the change of $S$ is $12k_i-\sum_{w\sim i}k_w+6$.
The change of $K$ is $k_j-k_i$. Hence
$\Delta M=12k_j-\sum_{w\sim i} k_w$ has conditional mean zero.
This gives an explicit surviving combination of contact and local
terms. The [triangle control](test_account.py) shows how biasing the
destination spoils it.

Write $\tau$ for the payment count at absorption. A finite walk
toward the deficit has a uniformly positive chance from every
holder on this finite graph, giving $\tau$ a geometric tail in
blocks. All moments exist and $M$ through absorption is bounded
in absolute value by a constant times $(1+\tau)^2$. Stopping first
at a finite cap and taking its limit therefore gives
$\mathbb E[S_{\tau}]=6\mathbb E[\tau]$.

The [reader](account.py) replays all 256 opposite openings, checks
every delivery against its recorded digest, sums $\Delta M$ and checks
it against the endpoint alone. The 79,348 payments give total $S$
of 462,739. The mean residual $S-6\tau$ is **−52.14 per release**,
with empirical standard error 18.74 and ideal independent-draw
standard error 16.44. The deviation merits an independent check.
These are reused records. No normal approximation or significance
threshold enters the identity.

To reproduce the ideal error, remove the deficit and let
$G=(I-P)^{-1}$ for the remaining transition probabilities, retaining
the loss into the deficit. Extend $G$ by zeros there. Each $G_{uv}$
counts expected visits to $v$ from $u$ before absorption. From source
$s=6$, the row sum gives $\mathbb E[\tau]=306.798500\ldots$.
For neighbours $w,v$ of $i$, the expected sum of $k_w k_v$ over
visits to $i$ is

$$
 H_i(w,v)=G_{sw}G_{wv}G_{vi}+G_{sv}G_{vw}G_{wi}
 -\mathbf1_{w=v}G_{sw}G_{wi}.
$$

The two terms count the two orders of earlier visits, subtracting
the duplicate when the two times coincide. Distinct increments of
$M$ have zero covariance by the conditional mean. Expanding their
conditional second moments gives

$$
 \mathbb E[M_\tau^2]=
 \sum_i\sum_{w,v\sim i}(12\mathbf1_{w=v}-1)H_i(w,v)
 =69{,}185.268583\ldots .
$$

The code evaluates this with rational arithmetic. Divide by 256 and
take the square root for the model standard error of the sample mean.

## 2b · What could still weigh differently?

A clock difference between two holders can measure different local
waiting costs. Interpreting it as the conserved amount carried by this
payment would require an account outside the class above. The mixed
difference tests contacts between empty holders. Energy involving a
live balance, stores using the route history, collective responses and
work exchanged with another system remain possible. The squared
difference prediction uses uniform routing and the chain of payments.
It supplies no physical energy scale. Neither a local force nor a gravitational
coupling follows. A gravity test still needs to identify the same measured
source in a prediction for motion or signal returns. The final OPH law
remains open.

~~~sh
python -B -m model.candidate_laws.folio.openwave.account
python -B -m pytest -q model/candidate_laws/folio/openwave/test_account.py
~~~
