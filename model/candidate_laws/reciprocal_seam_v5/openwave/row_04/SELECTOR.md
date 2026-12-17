# Can A recognize a visitor without knowing its colour?

**2b → 2a.** On the [v5 shared records](../world/README.md), local
contact order selects the pair in the [arrival trial](README.md)
without reading a colour or a later outcome. A load test certifies
who arrived on **219/8192** of all fresh starts, for any sharp labels
of the initial singles. After checking the two charges, A can use
just its own colour reference. Two rates at A give the exchange
probability and the fraction of visible launches. Visits three and
four are then predictions.

[Selector and calculation](selector.py) · [Checks](test_selector.py) ·
[Primary and release](../../SPEC.md) · [Opening reports](../world/origins.json)
· [Contact lists](panel.json)

## Select by recorded order

Use Level 202 job `20261216-v5-r13952-02`, seed 2026120202, shot zero,
radius 13,952, [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The calculation uses the archive for the matched names, loads and
enrolled order. It never regenerates stock labels from that seed.

Identify C by count zero at observer 0. Take C's last enrolled contact,
with A. Require that it opens A's two contacts, and follow the second
to F. Require that this opens F's two, then follow its second to H.
Require that it closes H's three. Call H's first two partners T and X
in that order. Fail if the pattern breaks. The result, subtracting
1597150000 from the names, is

| Holder | Result | Local record |
|---|---:|---|
| C | 1118 | Contacts of ranks 6, 15, 19 |
| A | 1119 | C then F, ranks 19, 20 |
| F | 1117 | A then H, ranks 20, 43 |
| H | 1114 | T, X then F, ranks 5, 41, 43 |
| T | 1115 | Two earlier single encounters before H |
| X | 1161 | Last meets H |

[Admission](../world/frames.py) covers all 22 predecessor homes.
Each of seven receivers using any of the four views recovers the same
selector. Renaming the addresses preserves it. Keep the named contact
records alongside the views. Projected positions can coincide.
The [panel extraction](panel.py) started from the previously chosen
addresses C, A, F and H. Given that panel, observer 0 and matched
contact lists, the selector recovers the route without looking up those
addresses. The rule is retrospective. Why an observer would choose
this panel, this rule or a further release remains open.

## Custody from loads

Stop the primary with loads 2,1,1,2 at C,A,F,H. Require also that H
entered its X comparison single. T started single. Each earlier
partner met T first and started single, so both visits were identities.
H was vacant before T. Its single at X must therefore be T's. For C to
finish double after meeting the initial single at A, C had to retain
a double. A then had to retain its single against the initial double
at F. Thus F was double going into HF. To finish single while H finishes
double, F must have received a single from H. A single at H on both
sides of HX stays there under every allowed load pairing. This proves
that F acquired T's original stock.

The exact enumeration recursively closes the four terminal lists under
earlier visits. On 23 contacts it sums all sharp placements using
one padded fair bit per contact. Equal loads stay. A strict division
always creates two new singles, and the two orientations give identical
load and ancestry answers. Each odd choice leaves a distinct recorded
bit. Later comparisons depend only on loads for this question. The
[tests](test_selector.py) check this reduction against all 49 ordered
sharp inputs. Ancestry indices are proof aids. The guard uses loads only.

| H incoming at X | Origin at F | Starts out of 16,384 |
|---|---|---:|
| 1 | T | 438 |
| 0 | X itself | 126 |
| 0 | 1160 or 1162 via X | 21 or 7 respectively |
| 0 | Newly divided single | 46 |
| Either | Terminal pattern absent | 15,746 |

A keeps its own stock in every accepted terminal pattern. Without
the early report **100/319** of load-only acceptances are replacements.
The earlier [7/153 result](README.md) also requires positive terminal
charges for its particular inputs. When T and A have positive charges
the full load guard already puts two positives on FA. A zero or negative
single can pass the same load test. Check charges independently before
using the next inference. No probability distribution over initial
colours is presumed.

## One holder, two rates and two held visits

On fresh sharp trials keep a common preparation through the guard,
check that F,A have charge +1 each in thirds and keep the exterior fixed.
A retains a calibrated reference to its own sharp initial colour and
compares its terminal colour at matched visit n against that reference.
This access is supplied separately from the opening load reports.
Score failures as zero. Let V be the all-start probability of
passing those checks **and** having distinct colours. With equal charges
the link phase is common. For a constant angle θ per exchange visit
the two orders evolve by cos θ I + i sin θ S up to a common phase.
Thus the change rate Rₙ = V sin²(nθ). No calibration of T's colour
against A's and no position read during release are needed.

For R₁ positive the first two rates determine

    p = sin² θ = 1 − R₂/(4R₁),       V = R₁/p,
    R₃ = (R₂−R₁)²/R₁,              R₄ = R₂(R₂/R₁−2)².

The inferred V cannot exceed the load guard probability G = 219/8192.
For example, R₁ = G/4 and R₂ = 7G/8 each pass that bound separately
but imply p = 1/8 and V = 2G, impossible on this panel. This check is
on exact probabilities. With sampling error, test compatibility over
the rate intervals. The sign and period aliases of θ remain. At R₁
zero there is no inversion. The v5 value p = 1/2 predicts R₂ = 2R₁.
Absolute rate errors at most ε < R₁ give an error in p at most
3ε/[4(R₁−ε)] at that value.

For a computed example, supply A with 2 and mix T equally between
1 and 2 without reporting the choice. The five
all-start rates beginning at release are 0, G/4, G/2, G/4, 0. A
comparison with p = 1/4 and V = G matches visit one but gives 3G/4
at two. On v5 a copied and unread answer at one instead gives G/4
at two. Per-rate errors below G/8 preserve the sign of the latter
contrast. The [tests](test_selector.py) use all nine positive pairs,
including the three blind equal-colour controls. These are calculated
probabilities. The single-holder inference assumes sharp preparations,
a stable reader and a common repeated exchange. It does not certify
entanglement against arbitrary instruments. See the [two-holder
witness](Custody.lean) for its different assumptions. Terminal access,
the release and the placement of the control copy are supplied.

From the repository root with project dependencies run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$m.selector"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_selector"
~~~
