# A joint catch can hide opposite launch signs

**All ten local payment books agree. Even changing which two
neighbours keep the clock reports fails to reveal the launch sign.**
This is an exact pair of prepared histories on level-indexed repair
v0.1. The final law remains open. The sign is the [calibrated
count modulo three](../../particle_identification/charge/README.md).
Its electric interpretation remains open.

## 2a · Same start, same preparation cost

The [two-reader test](CREDITS.md) certifies a joint arrival. Its
further inference about the donor used a fixed opening. Here we
keep the common start and change the preparation by ordinary
payments. [Prediction before acquisition](EXCHANGE_PLAN.md)

Use the [27 residents](APERTURE.md) except for one vacancy at
U = 32674367. Call 32674364 X, 32674341 K and 32674360 B.
X pays K first and U second. K returns to X first. X has price
+1. K, U and B have price zero. Prepare an isolated copy of the
three roles X, K and U with the same prices, ready doors and vacancy.
On the first mounting use 32674326, 32674321 and 32674323 respectively.

One grant at U fills the vacancy. One at X also fills it, through
X to K, K to X and X to U. These are the only three payments in this
part of the experiment. Make the opposite choice at the isolated copy.

| Preparation at the guide | At the isolated copy | Grants at launch | Launch sign |
| --- | --- | --- | ---: |
| Fill U directly | Fund its X | X and X | −1 |
| Fund X | Fill its U directly | X and B | +1 |

Each preparation uses two grants worth +1 in total. Both leave
one resident at each of the same stations. The price of the full
experiment from the common start is therefore 0 on the first row
and −1 on the second. The launch column compares each release
against its own settled preparation.

## 2b · Which records agree?

On the second row X now pays V directly. B pays 32674339, which
pays 32674342. Its payment to K reaches a door already set toward P.
The arms converge as before. P's second receipt reports V's credit 2
and V's third reports P's credit 1. D = 32676953 can pay twice
before it needs a grant. All three of their payment books agree from
the common start through clearance.

In fact every payment book within **two contacts** of D agrees.
The ten registers there allow three even and seven odd reader choices.
We reconstructed the clock reports for all 21 permitted pairs and
then repeated the experiment with each pair as the two native readers.
Each pair's two complete journals agree between the preparations.
Three mountings and two priorities give 126 such comparisons. These
are separate runs. Each run has just two designated readers.

The test includes all earlier entries, without a flag announcing the
end of preparation. Inside this region no grant is added at either
stage. Any rule restricted to these journals gives the same answer
on both histories or, for a randomized rule, the same distribution.
At three contacts X can distinguish the histories. Its second
payment goes out before K's return on the first row and after K's
return on the second. X also knows its own funding.

### Where did the difference go?

At the catch, compare each reading against its own prepared opening.
The price measurements give the following changes. Omitted changes
are zero.

| Launch | P | Q | V | D | K | X |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| X and X | −1 | −1 | +1 | 0 | 0 | 0 |
| X and B | −1 | −1 | +1 | 0 | +1 | +1 |

K is only two contacts away. How can its complete payment book
agree if the last two columns differ? Both times K hears X, pays X,
hears 32674342 and pays P. On the second row its first two entries
belong to preparation. On the first row all four belong to the
release. Comparing the complete books gives no shared launch marker.

The earlier return left −1 apiece at K and X on the second row.
Those changes cancel the two extra +1 readings against the common
start. The isolated copy holds the corresponding pair on the first
row. K can separate the launches with a supplied comparison at the
preparation boundary. A price probe on a copy there finds K ready to
pay X on the first row and P on the second. The launch marker or
the copy is additional apparatus. The result excludes inferring
the launch sign just from the two-contact journals. It leaves open
a different detector, a larger region and a different particle
observable.

The [paid return](ECHO.md) tests whether the nearby observers
can recover the distinction with additional grants.

## Reproduce

Run `python -IBS exchange.py` for the [payment and price
checks](exchange.py) on the [stored records](exchange.json.gz).
Use `python -IB exchange.py --repeat` for both Level 202 collar
widths, four and seven. The price instrument uses the original
station index order. Separate copies put P and V in the reader slots
while preserving priority. The complete payment words agree between
the two acquisitions.

Run `python -IBS neighbours.py` for the [all-pairs
comparison](neighbours.py) of local words and delivered credits.
Use `python -IB neighbours.py --repeat` to compare each pair of
expanded native journals on the width-four collar.
