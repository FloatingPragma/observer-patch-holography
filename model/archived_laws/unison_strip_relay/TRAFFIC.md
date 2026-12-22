# Can unsigned traffic determine a rest reading?

Unison Strip Relay is an experimental law. The final law remains open.
A receiver gets one number per occupied home and the neighbours
within that set. It can recover the resting strip length on
every complete trip below. The reader needs no clock, beam,
direction of movement, transition order, position of a mirror,
amount of incoming work or catalogue of preparations.

## 1 · Substrate

Assume one closed excursion on an induced path. Its leading
direction can be either one. In the following proof take
that direction as positive. At the source the body first makes
\(m\) rest cycles of \(r\) links out and \(r\) back. It then
makes \(n\) cycles of \(a\) links out and \(b\) back, with
\(a>b>0\). At the final cycle mark it turns round and repeats
the moving word in reverse orientation \(n\) times. Each step
increments the departure count at just one home. A single
neighbouring transfer costs one. All counts are integers.

Write \(d=a-b,\ D=nd\). Take the source at zero. The left
and right extremes of the moving trace are \(-b\) and
\(D+b\). Require \(0<r\le D+b\), so the resting trace fits
inside that support. This includes every successful impact,
since \(r<a\le D+b\). The message rule provides the counter.
Restricting to one such body without other traffic in the
counter is a preparation condition.

## 2a · Observer measurements and effective quantum fields

**Finite reconstruction.** If \(m\ge2\) and \(r\ne D\), the
home totals and their adjacency determine \(m\) and \(r\).
This holds even if the interior comparison tickets can be
created or destroyed at impact. In particular the reader
does not impose \(ab=r^2\).

First follow the path from either leaf. Closed passage makes
the two directional counts on every link equal. The first
home gives that count on its only link. At the next home
subtract the preceding count from the home total. Repeat to
the other leaf and check a zero remainder. The result is a
profile \(F\) of length \(W=D+2b\), known up to reversal.
Reject a broken path, a missing return or a nonpositive link
count.

Index links starting at zero at the left. For each
\(0\le i<n\), the positive outward run from \(id\) uses the
links from \(id\) up to \(id+a\) in source coordinates,
excluding the far endpoint. The corresponding positive
part of the returning run covers the preceding \(b\)
links. They join at \(id\). Thus
\[
  F_j=G_j+m\,{\bf1}_{[b,b+r)}(j),\qquad
  G_j=\sum_{i=0}^{n-1}{\bf1}_{[id,id+E)}(j),
  \qquad E=a+b=W-(n-1)d .
\]
The moving part \(G\) reads the same backwards. The rest
interval is centred exactly when \(r=D\). Otherwise
\(\max_j |F_j-F_{W-1-j}|=m\). Reducing each reading modulo
this measured integer removes the entire rest interval.

### Why there is only one possible moving profile

Consider any two moving profiles at the same width. If
different, their first unequal entries differ by one.

To see this, take the first differences with zero padding.
The starts give positive unit jumps at \(0,d,\ldots,(n-1)d\).
The stops give negative jumps at the same positions shifted
by \(E>d\). With one cycle the profile is constant. Otherwise
its first rise after the common start is at \(d\). This proves
the assertion for unequal first rises and for comparison with
a constant.

For a common d and two counts \(s<t\), the first possible
difference is at the earlier of \(sd\) and \(W-(t-1)d\).
The longer list has an extra start at the former and its first
stop at the latter. If different, the earlier jump has size one.
If equal, the respective lengths are \(td\) and \(sd\).
Each profile is the convolution of s and t unit trains spaced
by d with an interval of d ones. Commuting the trains gives
identical profiles.

Consequently two different profiles cannot agree modulo any
\(m\ge2\). The actual profile exists, so it is determined.
The number of entries where \(F-G\) equals m gives r. The
algorithm retains every compatible itinerary. Neither a full
rank assumption nor a guessed direction enters the proof.

### Limits

In the rectangular mechanism \(ab=r^2\) forbids \(D=r\).
Otherwise \(n(a/b-1)=r/b\) and \(a/b=(r/b)^2\) would make
\(1+4n^2\) a square. It is strictly between the squares of
\(2n\) and \(2n+1\).

One rest cycle does not suffice in the wider class. At
\(m=1\) the triples \((a,b,n)=(4,1,2)\) with \(r=2\)
and \((7,1,1)\) with \(r=4\) both allow the unoriented
profile \((1,1,1,2,2,2,2,1)\). Only the former conserves
the interior. Insisting on conservation to discard the
second would use the very relation the comparison tests.

## 2b · Emergent consensus universe

For a successful rectangular trip the two stationary release
counters would give \(2r\) together. The same number follows
from the actual net work and the number exchanged at reflection.
The traffic reconstruction makes an additional prediction for
those meters. It can also separate trips with identical signed
currents at every field update. The unsigned counts are extra
local records in this law. The old field instruments do not
acquire them by implication.

The count does not assign a physical unit to a strip. A second
body, missed turns, a branched path or an incomplete capture
can invalidate the inference. The theorem supplies neither
stable particle identity in three spatial dimensions nor a
clock for intermediate events.
