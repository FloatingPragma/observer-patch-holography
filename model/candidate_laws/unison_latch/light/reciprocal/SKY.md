# A chart at observer 8 and a six-event test

**Home 8 can put itself at the origin.** The [chart](sky.json)
takes one ordinary settled history, 202612928, and the [static
patch example](RETURN.md). It gives directions, radar ranges and
permitted event times for all 1,680 appointments over 14 active
writes. This is a retrospective example selected after seeing
its tight schedule. The radii and subperiod times are predictions
of the decoder. There is no measured radar echo in the data.

[Reader](sky.py) · [Checks](test_radial.py) · [Receipts](fresh.json.gz)
· [Delivered measurements](fresh.npz)

## 2a · Which values does 8 have?

On write 11, 8 visits contacts 0, 61 and 2. At 61 with home 11
the recorded offers are −1.672606 and 3.520827 rounded, the gain
is zero and the close is 0.386279. Observer 8 can also read the
other homes' lists at delivery. Set the first active close at
time zero on the home clock. The chart assigns contact 61 time
9.280086, range 0.024789 in light-period units and bearing
$(−0.694,0.481,−0.536)$, with outward direction last. A prompt
radar exchange would use times $t\pm\text{range}$.
The inward turnaround of 8's own proposed reference has range
0.055762. Its existence is an extra assumption.

For each proposed station form the optical hyperboloid point
$(\cosh u,\sinh u\,n)$, with $u=\operatorname{atanh}(Hr)$ and
unit direction $n$. Boost the home to the optical origin. For
the spatial part $v$ in that frame use bearing $v/|v|$ and range
$(\beta/H)\operatorname{asinh}|v|$. The [test](test_radial.py)
checks the hyperbolic cosine law for **every pair** of meeting
and home positions against their proposed signal times. Another
home can use its own origin without changing those times.

In the chart file positions 0–119 are contacts, 120–199 are
homes, 200–279 are the radial turning events of the references.
The index within each block follows the delivered address. Zero
bearing encodes the origin. Each frame gives the time of the
turning events, appointment times and recorded gains. The latter
are also recoverable directly from the recorded load words.

## 2b · Which order is shared?

Inside a write, make a directed edge between consecutive visits
of each home, identifying both parties' copies of a meeting.
Take the transitive closure. The chart allows all 10,026 ordered
pairs on this history. Its earliest schedule also allows 40,778
other directed pairs. Those counts concern potential signal
paths. They do not establish that any additional signal was sent.
The [order of imports](../../CONES.md) is a different comparison.

**Changing the times cannot remove every extra pair** on these
sites in a rotationally symmetric spacetime. On write 11, home
11 records $61\to68\to63$, and home 9 records $63\to7\to5$.
The complete closure puts contact 60 in neither direction with
61 or 5. Call the chain $A,B,C,D,E$, and the other event $F$.

Suppose the sites lie on a common spherical surface with a
timelike history at every direction. The radius may vary. Assume
that every rotation of a causal pair at its two layers is also
causal. This is a continuum symmetry assumption stronger than
icosahedral symmetry alone.

Take $C'$ at the layer of $C$ in the direction of $F$. We can
rotate the first two legs separately to give a causal route
$A\to B'\to C'$ and the last two to give $C'\to D'\to E$.
Indeed, to place $B'$ the two required angular lengths and the
angle from $A$ to $F$ must form a spherical triangle. If $x,y,z$
are their cosines the Gram determinant
$1+2xyz-x^2-y^2-z^2$ is 0.009311. For the other two legs the
determinant is 0.006482. Both are positive and the pairwise
minor tests hold. The [checks](test_radial.py) construct both
unit directions explicitly from the supplied geometry.

Now $F$ and $C'$ share a station. Either $C'$ is no later than
$F$, giving $A\to F$, or $F$ is no later than $C'$, giving
$F\to E$. [forced_extra](Clock.lean) checks the implication from
the two placement witnesses, symmetry, transitivity and
comparability along the station. Both options contradict the
proposed exact identification.

This is a restriction on identifying the appointment order with
the whole spacetime causal order. A network can record which
transactions actually informed another and leave unused paths
available. Other assignments of meetings to sites, additional
recorded dependencies, discrete symmetries or anisotropic
propagation call for a separate test.
