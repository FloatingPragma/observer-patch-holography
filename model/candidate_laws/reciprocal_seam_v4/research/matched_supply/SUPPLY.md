# Which electric readings pay for a transfer?

The guide uses [the open chain](../open_guide/GUIDE.md) with full
B contacts and empty A contacts. R receives a lower in half the
strict repairs and offers it to A₀. All occupied guide seats use
the same ordinary lower. The change concerns the supply and the
implementation of the signed comparisons.

## One moving lower pays a sequence of prices

Use the [ordinary outward field rule](../../../reciprocal_seam/electric.py).
A lower moving forward into a vacancy increases that link's
reading by three. Store the counterpart of a backbone field F
on a separate path of J links where J is the largest |F|/3 over
the permitted occupations. Its movable lower occupies position
j = |F|/3. With the lower at zero, link r has outward reading
−3r for r from 1 to J. Park one extra lower on a leaf at each
interior holder and put a chain of 3J colours beyond the last
holder. Summing charges to the right of each cut gives the
stated fields with zero exterior everywhere.

At position j the first j readings have increased by three.
Moving to j+1 changes just the next field, from −3(j+1) to
−3j. It releases 9(2j+1) squared field units, exactly the cost
of increasing |F| from 3j to 3(j+1). The opposite move restores
both records. The [rail](rail.py) checks for an adjacent
exchange with opposite price change using the actual link
readings. There is only one matching neighbour for a requested
nonzero change. All parked fields enter the price.

A strict repair at field zero uses a one-link counterpart.
Either the paid lower arrives with field +3 and the rail moves,
or the upper arrives with zero field and the rail stays. Both
collars survive. A second rail pays the subsequent donation.
Each rail starts at the position specified by its own initial
main field. Their records remain coherent until comparison.
An unread permanent copy of the donor rail position distinguishes
the branches and removes the signal.

For a tip at bias f set c = −f. The A tip readings are f and f+3.
The B readings are −3−f and −f. A matching one-link rail begins
with field c−3 and ends at c. Its position order is reversed at B.
For c = 1 attach one held colour at the start. For c < 0 attach
one held lower and 3+c colours there. Use 3−c colours beyond the
last holder. These choices cover f from −1 to 3 and give zero
exterior on the supply. The held exterior pair setting the main
tip bias remains a preparation input. A matched rail removes
the variable tip price. With no such rail the price difference
is ±((f+3)²−f²)/108.

## Local signed comparison

Order the stock seats as home, tip, next home, next tip. On an
unequal pair exchange the two occupations and write the unique
changed fields with their counterparts. On an equal pair hold
every stock and field. Give the empty word sign s and the double
word sign −s. On an A contact take s = +1 and on B take s = −1.
The unequal contact exchange has sign +1. For the resulting
involution S use g(I−S) with g = π/4. The occupied A and empty
B word each cost 2g. This supplies the flag prices of the open
guide through a signed rule on the stocks.

On a bridge from contact j to j+1, seat r to seat r, use both
choices of s with equal weight. On unequal pairs both exchanges
carry sign (−1)^(j+r+1+n) where n is the occupation of the
intervening seat. The weak setting adds opposite phases ±θ on
the forward exchange and conjugate phases on reversal. Each
signed operation squares to identity. Their average leaves a
constant diagonal g and hopping with the original sign at
strength g cos θ. With θ = 0 this is precisely the open-guide
bridge after removing the common g. A single signed involution
with an unchanged equal word could only have eigenvalue ±1
there. It cannot give the required zero diagonal of the averaged
exchange while retaining a whole unequal swap at this gain.

The [machine](machine.py) sums simultaneous terms, cancelling
common field and identity prices. A bridge requires a matched
rail for every backbone edge on its path. A missing rail
disconnects that bridge. No variable backbone bill then enters
the motion across that cut. The [audit](audit.py) checks every
changed tip and backbone link and compares the full generators
without tip supplies. Each admitted stock word has a unique
electric and rail record. The map adjoining these records is
an isometry. The generators intertwine on its image because the
prices and every signed off-diagonal entry agree. This transfers
the coherent measurements that also recombine the rail records.

## Resource cost and limits

| A receivers | Backbone path lengths including R | Additional supply holders | Constant squared field sum on backbone and supplies |
| ---: | --- | ---: | ---: |
| 2 | 1, 2, 2, 2 | 35 | 458 |
| 3 | 1, 2, 2, 3, 2, 3, 2 | 75 | 1461 |
| 4 | 1, 2, 2, 3, 4, 4, 4, 2, 3, 2 | 135 | 4302 |

The four-receiver numerical accounts totalled 757. The larger
constant includes all parked supply fields. It cancels within
one booking. The source repair, optional tip supplies and
controller are separate. Every value |F|/3 from zero to J occurs
in the checked sectors. Its squared price is distinct. An
independent compensator with a sharp price determined by one
movable position needs at least J+1 positions. The path attains
that bound within this class. It gives no lower bound for
parked stocks, shared supplies or controller complexity.

The joint swap, its signed lifts, the phase setting, the
synchronization and the designation of counterpart contacts
are construction choices. The ordinary v4 swap and field
account alone do not generate those choices. There is no
claim of a circuit on the registered v4 scheduler or of a
particular spherical embedding for these supplies. The
disconnected tip control recovers the bare charged arrival.
The broader service and its other predictions need their own
domain checks before any change of candidate.
