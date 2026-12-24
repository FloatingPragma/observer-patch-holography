# Can the detector use only sign reports?

**2a · Observer measurements.** The [balanced detector](BALANCE.md) seems to require an adjustable threshold and an analogue response at a preparation port. A comparison of ordinary signs suffices if the apparatus can steer independent probes, reuse each of the two signed ports locally and keep its work private. These are design requirements. The original passive journal does not grant them. The final law remains open.

## Choosing the winner

Let $r,s$ be unit proposal directions. The first beats the second at $u$ exactly when the two signs at $u$ on $r+s$ and $r-s$ agree. Their product is the sign of $(u\cdot r)^2-(u\cdot s)^2$. Equality has probability zero for independent uniform directions. Use one more sign to interrogate the winner. Every call to a prepared filter returns one bit. The detector never passes a filter's magnitude or its address to the decision rule.

## Removing the offset

The tilted reading compares $u\cdot m+g$ with zero for a probe $m=Mr$ and a known displacement $g=b\cdot r$. Neither control depends on the preparation. With zero displacement use one sign. Otherwise change the overall sign and the direction of $m$ if necessary to ask $u\cdot m>t$ with $t=|g|$. Let $w=m/|m|$ and $h=\sqrt{|m|^2-t^2}$. Here $h=c|r|$. Use the following procedure when $0<c\le1$. For the endpoint $c=0,d=1$ the first gate transmits with probability $(1+u\cdot z)/2$ and the second simply compares $v$ with $z$. No offset is needed.

Steer probes around $w$. For $N=4,8,16,\dots$, choose $N$ equally spaced directions $s_j$ on the perpendicular unit circle.

1. If any reading on $hw+t s_j$ is negative, return false.
2. If every reading on $hw+t s_j/\cos(\pi/N)$ is positive, return true.
3. Otherwise double $N$.

To check the rule write $a=u\cdot w$ and $l=\sqrt{1-a^2}$. The comparison is $ha>tl$. When $a<0$ both fail. Otherwise this follows by squaring. The worst transverse projection among the $s_j$ lies in $[-l,-l\cos(\pi/N)]$. A negative reading in step 1 therefore certifies $ha<tl$, while all positive readings in step 2 certify $ha>tl$. At a strict gap one of the decisions is reached after finitely many stages. The excluded equality is a great circle of probes for each fixed input when $c>0$. Use interval refinement for undecided numerical signs. Exact ties at redundant polygon vertices need not delay a decision since either certificate alone suffices.

This constructs a binary interface for the real-setting refinement argument. The controls still shape the *probe*. Neither the number of interrogations nor the intermediate bits are public. The accessible preparation is held fixed across retries and a single outcome is delivered.

## Replay test

Use the [previously fixed transverse trials](BALANCE.md) at the same two settings. Reexecute the complete repair on all 512 bookings in each orientation with only sign outputs from the filters. Compare every delivered word to the saved affine experiment. Require the complete uncompressed hashes to agree. This checks an instrumental replacement on the same preparations and draws. It is not a new independent sample. Changes of random consumption on a numerical tie can in principle produce different histories and must be reported.
