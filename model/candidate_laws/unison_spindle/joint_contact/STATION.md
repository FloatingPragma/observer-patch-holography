# Can a hand stay at one station and keep reporting?

**At most one active sign can fire between exchanges.**
A home that keeps its hand through a change in load ends
with one unit. It needs an exchange before it can record
another active sign. The [joint operation](README.md),
Unison Spindle and Unison Loom share this restriction.
The final law has not been found.

## 1 · A limit from the contacts

Follow a home through any consecutive sequence of contacts
at which it never exchanges hands. At each contact the
[repair](https://github.com/muellerberndt/large-defect-collider/blob/5e1371f8276a9b01989c3dbc855c178da660f31d/docs/kernel/sphere.js)
balances two loads drawn from zero, one and two. The
[exchange](../../unison_loom/law.py) occurs on an odd
total if the home's load changes.

* At an odd total the home therefore keeps its load.
* At an even total the only change takes zero and two
  to one and one. Once at one the home must keep that
  value until an exchange.

Induction gives at most one load change in this whole
sequence. The active reader fires once in any report
with at least one change. This proves the sign limit,
including stretches longer than one report. A private
seal has a separate trigger. At an odd relay comparison
one allocation keeps the loads and the other reverses
them. Only the second exchanges hands. A hand cannot stay at
the relay under both choices. The [Lean proof](Contact.lean)
checks both facts. The [tests](test_joint.py) exhaust
the 648 three-contact cases, check the partner's words
and exhibit two signs with an intervening exchange.

On a settled sphere let the starting counts of vacancies
and doubles be $n_0$ and $n_2$. Strict repairs consume one
of each, all other changes preserve both counts and
settlement exhausts at least one kind. At most
$2\min(n_0,n_2)$ active signs can therefore come from
homes with no exchange during the firing report. This
argument bounds readings at a home. A traveller can carry
its reading elsewhere.

## 2a · What the receivers count

Use all active reports in the [same settled panel](README.md#1--what-changed-in-the-repair),
including those beyond report 47. Receivers 0 and 79 on
Level 1 and 0 and 319 on Level 2 compare their copies.
The [reader](station.py) checks every active firing mask
across the three operations against the shared transfers.
Count once per booking. The sign values play no role.

| Selection | Level 1 | Level 2 |
| --- | ---: | ---: |
| Active signs | 14,442 | 224,427 |
| Upper bound from strict repairs | 912 | 7,988 |
| No exchange during firing report | 519 | 4,525 |
| Also prepared or reset immediately before | 475 | 4,146 |
| Also a first port that can mix the axes | 324 | 2,799 |

The last row counts opportunities for a single-opening
measurement at one home. A port that can mix the axes
need not give much information on the recorded settings.
The numbers are exact on these runs. The [counts](station.json)
bind both panel digests.

## 2b · What this costs on returns

Apply the [relay search](../contact_echo/relay.py) to
the Level 2 settings. This is a retrospective count of
opportunities. Keep every candidate with the same
separation of the two stations' incident corners as in
the [earlier study](../contact_echo/RELAY.md). Use starts
1, 3, 7 and 11 and the same 32-report horizon. Require
the observed launch to enable the reply. Count candidates
before the checks of alternative terminations and fixed
selection across assignments. Those checks can only
remove cases. The candidates overlap.

Of 926 candidates in 88 settlements, 424 in 84 settlements
have the active launch. At sender A search strictly after
the departure close through the return close. At relay B
search after reception through its next close. Require
just one opportunity from the last row of the table
inside each window, even if it covers only part of the
window. Nine candidates in five settlements qualify at A.
Eleven in seven qualify at B. **None qualify at both.**

The zero count concerns this sample and this particular
reading. The one-sign limit holds for every allowed
schedule. The receivers could use longer readings,
transported hands or field observations. A test with a
clock fixed at both stations needs a way to take repeated
readings there without coupling each trigger to a transfer.
A range also needs a measured signal speed and delay.

## Replay

After the [clock study](README.md#replay) run

~~~sh
python -B -m model.candidate_laws.unison_spindle.joint_contact.station temp/joint --study temp/clock.json --out temp/station.json --workers 3
~~~
