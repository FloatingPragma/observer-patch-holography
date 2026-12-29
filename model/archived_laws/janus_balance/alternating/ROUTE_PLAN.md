# Can the direction of the update also carry a response beyond a single face?

Experimental routed variant of [alternating Janus Balance](README.md). Janus is the reference candidate and the final law is unknown. This tests a propagation premise of OPH-09 and OPH-11.

## 1 · Substrate

Use all directed contacts. Every outgoing report starts from port 1 in the first orientation. A receiver must continue each incoming history exactly once, cannot send it straight back and uses the same cyclic rule at every home. The orientation of the next update selects the next or previous gateway in the native cyclic order. Each update reverses the orientation. Use the same weak and sharp instruments as before. Transmit the actual signed starting port, count and orientation by native pulses alongside the request and product. Send no origin or trajectory identifier in that header. The ordinary delivery of opening reports still determines settlement and records its own origin addresses.

At the first transfer after the opening, select every sharp answer as a possible source. From its emitting home and outgoing gateway predict the directed contact at the fourth subsequent transfer. Require graph distance four between these authors throughout. As a route control also predict the address if every subsequent turn were positive. These addresses must all lie within distance two of the source. Compare the full periods of both routing permutations independently of the finite duration of a booking.

## 2a · Observer measurements and effective fields

For a source let $p$ be its signed sharp reply, and $X=M\cdot u_p$ from the earlier [calibration](../RETURN.md). Read $Z$ as the product of the fresh pulses at the predicted endpoint if weak, zero for a sharp request. Never read a carried count, opening label or later pulse to form the forecast. Compare the two observers' direct books for each emission. At distance $h=1,2,3,4$ predict

$$
E[Z_h\mid p]=a_h X,\quad a_1=1,\quad a_2=1/2,\quad
a_{h+2}=a_{h+1}/2+a_h/6 .
$$

Write $g=1/\sqrt5$, $d=(3-2g)/5$. Estimate the mean of $X$ and the mean of $(X-g/3)Z_4$. Predict $g/3$ and $(d/3-g^2/9)a_4$ respectively. Test the latter against zero and the undiminished value $d/3-g^2/9$.

For a control use the fresh answer on the fixed-turn address in the **same books**. Predict zero centred score. Use disjoint pairs of trajectories for this control. In lexicographic source order take an address when neither its trajectory nor the trajectory actually reaching the control address has been used. Do this before reading which sources are sharp. Retain all selected sharp sources. The control interval must include zero.

## 2b · Shared comparison

Take 320 complete 20-home bookings from seed 23,500,000 and 128 complete 80-home bookings from 23,510,000, in ascending order, with the seed modulo three choosing the service order. Repeat the first of each under all three orders. Reconstruct the entire routing and all replies independently and require equal direct records. Use simultaneous 95 percent radii $b\sqrt{2\log(240)/n}$ for the six scores. Use $b=3/5$ for $X$ and $b=3/5+g/3$ for the centred products. These assume independent ideal tickets across distinct directed histories. Report any missed forecast or unresolved separation. Counted transfers and graph distances carry no independent clock or ruler calibration.
