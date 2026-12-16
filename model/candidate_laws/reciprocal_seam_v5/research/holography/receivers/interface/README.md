# What a receiver can reconstruct across an interface

[Lean statements](Interface.lean) · [Level 202 measurement](../SURFACE.md) ·
[Small omission tests](small.py) · [Level 1 results](small.json) ·
[Independent controls](test_interface.py)

**2a · Distinguishing homes.** If a leading comparison distinguishes
every home, the unordered collection of that comparison and its peers'
leading comparisons fixes every ordered service up to a unique relabeling.
Theorem **identify** matches the leading reports, then each optional
neighbour by the same bijection. This presumes matched local contacts.
On [Level 202](../surface.json) the first distinguishing depth for this
instrument is nine. The ten-deep reports suffice for the joins.

**2b · Agreement on first deliveries.** Fix one receiver \(o\) at a
time, the measured member set \(U\), and the serviced connections
among those members. A version is a count on that receiver's own
journal. No shared elapsed time is supplied. The [v5 home rule](../../../../SPEC.md)
includes an origin once at the first productive comparison that delivers
it. Its report is \(T(x)=(d(x),p(x))\) with home \(T(o)=(0,3)\).
Here \(p(x)\) is the incoming slot **at \(o\)**, even for a remote \(x\).

## From the recorded rule to the proof premise

Work on the reachable component of \(o\). Each service supplies the peer's
preceding version, so an arrival by version \(k\) is equivalent to a walk
of length at most \(k\). The two directions follow by appending one
service or reading off the last service. See
[holds_iff_walk_le](../../../../../../../Lean/Geometry/ObserverReceiptShells.lean).
At the first arrival the minimizing neighbours at \(o\) are precisely
the first hops on shortest walks from \(o\) toward \(x\). Reversing
the walk gives the delivery. The [registered tie rule](../../../../../reciprocal_seam/engine.py)
chooses the lowest such receiver slot. This establishes the meaning of
**Measured**, the premise of the Lean interface theorem. It concerns
reachable entries under the rule. An unobserved target past a journal
stop does not acquire a timestamp by this argument.

A candidate starts at a seed with its reported pair. Each continuation
adds one to the version. When leaving version zero, take the receiver's
slot for the first edge. Otherwise carry the seed or path's slot unchanged.
Compare versions first and slots second. The Lean relation **Route**
retains the seed, target, offered pair and continuation length.
**Wins** requires an attained minimum over these offers.

## Recovering the stop and membership from a marked core

Give receiver \(o\) only its home marker, the reporting core \(U\),
the ordered services within it and each serviced exit flag. Let \(m\)
be the first comparison that can pass outside, one plus the least
in-core version of an exit owner. **clear_iff** proves that all origins
through version \(k\) lie in \(U\) exactly when no such exit can be
taken in \(k\) steps. Thus \(m-1\) is the last complete version.
If no exit is reachable, every reachable report stays inside.
**confined** applies to every walk prefix through this cutoff.
**exactPrefix** equates the local and full winning tables there,
including membership and the lowest receiver slot. Attach each
recovered origin's own measured opening load. This requires neither a
target list nor an imported stop. The core marking and the service
test are inputs to the [prefix reader](../prefix.cpp).

**crossBall** uses only the shared service relation. If
\(d_C(B)+t_B\le T_C\), every step \(j\le t_B\) of every route from B
has C-version at most \(d_C(B)+j\le T_C\). Apply the preceding result
inside C's ball. The inequality is sufficient. On the measured
3,728 baseline, \(T_C=13{,}952\) guarantees B through 10,224.
The inequality alone says nothing about the next fourteen comparisons
through 10,238. This is addition of service counts, with no clock
synchronization assumed.

## Exactly which comparisons must be imported?

For \(y\) adjacent to \(x\), let \(P_y(x)\) extend \(T(y)\) by the
one-edge rule. The full reading obeys \(T(x)\le P_y(x)\) in the stated
order. Theorem **localBound** derives this from the full receiver law.

* **Version alone.** The indispensable sites are precisely those with
  no in-domain neighbour one version earlier. This includes ties at a
  local minimum. See **versions**.
* **Complete report.** The indispensable sites have no in-domain
  neighbour giving \(P_y(x)=T(x)\). Equivalently every such neighbour
  one version earlier offers a strictly larger slot. The condition holds
  vacuously when there is no earlier neighbour. See **strictSlot** and
  **exact_iff**.

Necessity holds even if the seed labels can be chosen arbitrarily, as
long as all sites must be recovered by this fixed continuation rule.
The final edge of any successful offer can use its predecessor's winning
report without increasing the answer. Thus a site lacking a realizing
predecessor has to be a seed. For sufficiency, follow realizing
predecessors. Each step strictly lowers a natural version until a supplied
site is reached. No other route can improve the result.

The receiver's home is public. Every other indispensable site has an
active neighbour outside \(U\) by the full reading rule and reciprocity.
Consequently **interface** applies to a set chosen using service exits
alone. It includes paths that leave and return multiple times.
The minimum seed sets above use the target readings retrospectively.
They are minima for independently solving each table with this reader.

## Reuse, length and information

* **compose** gives a smaller domain its own interface by querying the
  winners of a larger solve. Repeating this restriction requires no
  additional exterior data. **stage** bounds a realizing dependency
  length by \(\min(d(x),|U\setminus S|)\) for seed set \(S\).
  This bound counts continuations. The recursion visits strictly
  decreasing versions and no repeated unseeded site.
* **collar** says a home-only solve gets the pair at \(x\) exactly when
  some optimal full report is attained by a route confined to the
  retained domain. **wider** proves that once attained it persists under
  enlargement. For nested domains indexed by a nonnegative integer
  height, the least successful width is the least peak height along
  any shortest route with the winning first slot.
* **capacity** fixes the interior reader, receiver and the locations
  \(K\) of all imported nonhome labels. For versions from 1 through
  \(L\) and three possible supplier slots, there are at most
  \((3L)^{|K|}\) distinct recovered tables. Two distinct tables must
  differ on an import. This counts possibilities allowed by a fixed
  interface. It neither proves saturation nor identifies the number
  of service exits with proper area. Selecting \(K\) from the answers
  also requires communicating its membership.

## Errors and ties

With additive seed errors bounded by \(\epsilon\), each route's cost
changes at most once. The minimum changes by at most \(\epsilon\) at
every depth. If \(2\epsilon<1\), a noisy winning route has the correct
integer length before perturbation (**stable**). Rounding imports to
the nearest integer before solving also preserves the slots in this
regime, assuming exact imported slot labels.

For unrounded costs the sharp condition at \(x\) is that every seed
capable of the correct length also admits the correct slot at that
length. The two offers from any one seed have the same additive shift.
Thus the condition preserves the winning pair (**stablePair**).
If it fails, lowering just the offending seed by any positive amount
beats every offer of the correct pair (**strictShift**). If this seed
is the public home, add the same amount to all offers to keep home zero.

## Measured controls

[Reciprocal Seam v5](../../../../cloud/receipts/campaign.json), job
20261216-v5-r13952-02, shot 0. The Level 202 manifest SHA-256 is
~~~text
e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a
~~~
The [large replay](../surface.json) uses all 26,745 interface members.
All 1,069,226,865 interior version and slot pairs agree. Beyond each
public home, 497 positive minima are necessary and sufficient for
observer 0 and for each of its three direct suppliers. None are needed
for the other three receivers. The version-only and complete minima
counts agree in this domain.

A small test separates those two claims. The [Level 1 manifest](../../../../cloud/receipts/level1/manifest.json)
for seed 2026120113 has SHA-256
~~~text
464bb991a20658c92f919cbe7994b8a3a74c897bb52b8b8f4645b283bd26accc
~~~
Keep receiver 0 and omit each of the 79 other homes in turn. Match
local slots and service indicators from the archived electric readings.
The [test](small.json) recovers every retained pair from each interface
and from each retrospective minimum. Across these cuts, the interface
offers 204 nonhome imports, and 62 suffice for versions. Six further
imports preserve the winning slots. For example, omitting 27 leaves
version 5 at origin 24 but slot 2 replaces slot 1 without the extra
import. Adding \(1/1000\) to only the six slot-critical imports
changes six slots with all recorded minimum versions unchanged.

Run from the repository root with the mounted archive. The Lean file
requires only Mathlib and treats the measurements as explicit hypotheses.

~~~sh
mod=model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/interface
python -B "$mod/small.py"
python -B -m pytest -q -p no:cacheprovider "$mod"
cd Lean
lake env lean -DwarningAsError=true "../$mod/Interface.lean"
~~~
