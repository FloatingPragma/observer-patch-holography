# Does every sign that reverses carry the weak response?

**No.** In the [passive releases](FAN.md) two different binary signs reverse at every one of the 120 calibrated frames. One loses the entire odd component used to construct the weak pair. The other retains part of it. Five receipt bits suffice for the second test, and no function of at most four bits on the same panel has both properties.

This is a calculation on level-indexed repair v0.1. The final law remains open. The sign rule was selected after reading the books. It uses the [earlier drive calibration](../turns/THREE.md). Neither spin nor a weak charge is measured here.

[Changing the source orientation](ORIENTATION.md) defeats any single binary comparison of the same reports. One additional copy with a known relative shift resolves the lane-preserving case.

## 2a · Five reports on one panel

A bit is one for two successive receipts and zero for a receipt followed by an issue. Take the first detector at source one, detectors two, four and five at source two, and the last detector at source three, in the [panel order](fan.py). Write the five reports as $a,i,j,k,d$. On the Level 202 mount the registers are

| Panel | $a$ | $i$ | $j$ | $k$ | $d$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| One | 3786408 | 3943176 | 3960336 | 3953864 | 3604524 |
| Two | 3786072 | 3943212 | 3959580 | 3954072 | 3211356 |

The local sign is positive if $k=1$ or if $j=1$ and $i=0$. Otherwise it is negative. The joint sign starts with that answer and reverses it when $a=i=1$, at least one of $j,k$ is one, and $d=0$.

## 2b · What the calibration adds

Use the workers' issue counts modulo three in the earlier stopped experiment to fix its final door settings. Match those settings to the directly prepared triples here. This transfers the graph of turns for the comparison. The passive releases do not execute the stopped commands. They receive no command record. The two maps from reports to signs agree across Levels 4, 5 and 202, the two panels and both incoming priorities.

Let $Z$ be the central reversal on those 120 vertices and $T$ the sum of the twelve port shifts. For $\varphi=(1+\sqrt5)/2$ use the [previously fixed filter](../turns/THREE.md)

$$W=(T+6\varphi I)(T+3I)(T-2I)(I-Z).$$

This selects the odd eigenspace with $T$ eigenvalue $6(\varphi-1)$. It is four-dimensional before the [choice of reference frequency](../turns/HARMONICS.md). Both signs satisfy $Zf=-f$ identically. For the local sign $Wf=0$. For the joint sign $Wf$ takes nine distinct values. The filter compares different preparations. A single detector sees its bit alone.

## Why four reports cannot suffice here

Any function missing one source is a linear combination of indicators of the other two sources' joint reports. The [exact check](shared.py) finds zero filtered response for each such indicator. For the remaining choices of three or four bits, group the frames by the observed bit string. Join two strings if $Z$ carries some frame in one class to a frame in the other.

A sign changing under every $Z$ must alternate along each edge. If a component cannot be two-coloured, no such sign exists. Otherwise all possible signs are sums of the alternating component vectors, with an independent choice of sign per component. Each of these vectors gives zero under $W$ for every remaining choice. This proves the lower bound for a fixed subset of the eighteen specified bits and signs taking only the values $+1,-1$.

Run `python -IBS shared.py` here. The next physical comparison is an independent change of the joint reading on the same travelling excitation. [Testing colour separately](COLOUR.md) needs the individual port pulses in addition to the rotations.
