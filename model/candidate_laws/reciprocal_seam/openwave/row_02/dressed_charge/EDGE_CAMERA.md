# Can the recorded charge enter a positive guide without moving during preparation?

**Yes, on both shuttered Level 202 replicas.** The charged single stays at its recorded aperture during every loading exchange. The first signed reading of $-3$ thirds comes directly from the strict contact. On each replica a second measured lower gives a two-contact store with zero electric energy difference at the entrance. The observed stocks suffice. The controller supplies the remaining electric profile that makes the first charging line positive.

[Camera replay](edge_camera.py) · [Independent checks](test_edge_camera.py) · [Source and shutter convention](FRAME_CAMERA.md) · [Spectrum, bounds and clock](CHARGED_EDGE.md)

## Sources and choices

Use the Large Defect Collider release `20261203-electric-seams-v1`, `level202-r3000`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [source reader](frame_camera.py) checks the camera manifest SHA-256 `7c894e222c2ec37a622f4a294868f983c25a73519d8206b102490abdb2dc2757` and the [pinned row9 and face files](../measurement_audit/gateway_support.py). Addresses are owner offsets. Use the settled primary loads and charges and the signed readings on all incident enrolled seams. A full exchange followed by the recorded return leaves these values unchanged.

| Camera | Strict rank | Entrance $p_0$ | Strict peer $p_1$ | Store $x,y$ | Provider of the second lower |
| --- | ---: | ---: | ---: | --- | --- |
| row9 | 5 | 1569296118 | 1569296124 | 1569296119, 1569296116 | 1569296104, initially a lower |
| face | 10 | 1597173462 | 1597173463 | 1597173417, 1597173422 | 1597173417, strict rank 20 |

The entrance is the former vacancy in both records. The strict peer is the former double. The program checks original and final divergence, the load and origin of every negative stock, and the rank, material word, reverse slot and electric sign of each enrolled pair.

The guide designs use a fixed sequence of enrolled gateway slots from each aperture, given in `GUIDES`. The search extended simple paths through three-contact owners, trying larger camera rings first, with alternate routes around the controlled cuts and the store excluded. These are engineering choices. The two test sizes are 45 and 65, with the physical benchmark known. Retain every prefix of $4m+1$ sites through 45 on face and 65 on row9, **27 configurations** in total. The shorter face device supplies a second source at every common length. There is no maximal-path claim or physical rule here choosing a length.

## Electric work on the replica

1. Hold $p_0$ through every preparation step. On row9 clear $y$, bring the recorded lower to $y$ and swap it into $x$. On face the lower at $x$ and its reading towards $y$ are present at acquisition. Clear $y$ while holding $x$. Both stores then read $(L,0)$ and $E(p_0,x)=0$, $E(x,y)=-3$.
2. Exchange each occupied path position after the entrance with a recorded vacancy outside the path and store. Use endpoint transpositions excluding the path edges. Keep the two clock owners separate. Choose shortest available routes in camera slot order inside ring 82.
3. Starting at the second link, circulate measured $+1$ stocks as in the [camera detector](FRAME_CAMERA.md). Each alternate return avoids the current link and every earlier cut. The entire material permutation after each completed circulation is the identity. This covers all assignments of the three colours tied by the charge reading. Keep the first cut fixed and set the signed readings from the entrance to
$$
(-3,2,-3),\quad (-2,0,-1,-3)\ \text{repeated }m-1\text{ times},\quad (0).
$$

The [replica shutters](FRAME_CAMERA.md) set $C=0$ on this apparatus throughout. All incident electric registers retain their measured initial values until a booking changes them. One full exchange acts per loading comparison. Its phase is $-\sum E^2/108$ after the write, including parked incident links once. The last column gives the accumulated numerator. Electric work excludes the controller's own operating costs.

| Camera and length | Owners including clock | Incident contacts | Loading swaps | Initial $\sum E^2$ | Work times 36 | Phase numerator |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| row9, 45 | 317 | 493 | 3923 | 63 | 5489 | 10953517 |
| row9, 65 | 483 | 738 | 9089 | 90 | 15174 | 65658801 |
| face, 45 | 309 | 487 | 1964 | 63 | 3215 | 4276846 |

## What survives the reference and the controls?

To park the measured entrance charge, first swap $x,y$, then $p_0,x$. This leaves the path empty and the two lowers in storage. The outgoing store readings change from $(0,-3)$ to $(3,0)$. The changes in squared readings are $-9,+9$. Reversing the sequence gives the same two increments. Either sequence contributes $+1/12$ radians relative to holding for two comparisons, so activating once in each history pays the same phase. These operations need no distinction between two lowers occupying adjacent seats.

Release only the path edges, with all other incident material contacts held except the independent [neutral hand](FRAME_CAMERA.md). A move of the lower changes its forward reading from $E$ to $E+3$, giving an increment $2E+3$ in the diagonal of $12H$. Starting from zero at the entrance, all 27 profiles coincide with the corresponding [positive charging calculation](CHARGED_EDGE.md). Equality of the exchange edges and the measured diagonal differences transfers the finite matrix proof for the simultaneous unit-gain apparatus.

**Omit the circulations.** All material ends at the same addresses, with the same store and aperture. The first four diagonal electric costs in $12H$ become $(0,-3,0,3)$ for every configuration. On $v=(10,10,5,2,0,\ldots)$ the electric term gives $-288$, and the unit-gain exchange gives $6\sum_j(v_j-v_{j+1})^2=228$. Thus
$$
\lambda_{\min}(H)\le\frac{-60}{12\cdot229}=-\frac5{229}.
$$
The strict source and vacancy loading alone fail the positive threshold test on this apparatus.

The second cut gives an obstruction independent of the distant supports. On any such path of at least four sites with zero storage offset, unit gain and $E_0=-3$, write $F=E_1$. The first three electric costs in $12H$ are $0,-3,2F$. For $u=(2,2,1,0,\ldots)$,
$$
12H u=(0,0,2F,-6,0,\ldots).
$$
If $F<0$ the expectation is negative. At $F=0$ the expectation vanishes while the vector is outside the kernel, impossible for a positive semidefinite matrix. **A positive threshold therefore requires $F>0$.** Both cameras read $F=0$ before intervention. Swaps involving only vacancies, weak singles and doubles change this reading by multiples of three. Reaching the specified $F=2$ requires colour current in the declared exchange apparatus. The argument does not exclude other positive profiles.

Use $p_0$'s continuing record program with matched counts at the participating readers, at exchange exposure $1/3$ per comparison. The camera records establish neither coherent long waits nor an elapsed-time comparison between cameras. The scheduled phase predictions depend on the clock, the commissioned cuts and the simultaneous generator. Opening the full face chart changes the dynamics. The fixed inventory cancels an additive energy per unit load in both alternatives, leaving an insertion energy relative to this particular store. The [electron comparison](CHARGED_EDGE.md) fails on the tested lengths under its stated calibration.

## Reproduce

The first command requires the [Collider camera directory](https://github.com/muellerberndt/large-defect-collider). The tests use an independent trivalent graph and the full set of path lengths.

~~~sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.edge_camera ../large-defect-collider/docs/LSS/data/player-electric
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_edge_camera.py
~~~
