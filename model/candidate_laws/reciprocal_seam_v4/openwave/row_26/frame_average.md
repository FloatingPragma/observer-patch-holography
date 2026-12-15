# Can the four stations recover all six lengths for any GH preparation?

**Yes, with a shared choice of filters and one transmission in reverse.** Every reference sign has mean at least 1/8 before instrument losses. The same six lengths come back even as the measured GH exchange price changes. This is a control on the [colour ruler](colour_ruler.md), with [four tests](test_frame_average.py).

## 2a · Keep the preparation fixed

Use the [nine registered holders](nine_markers.md) and the same continuing counts from just before DG. Prepare any joint colour input on G and H. All bystanders are independently uniform. On fresh copies replace only the sender, and use the same G, D, H, I port turns as the [four-station comparison](colour_ruler.md). Write p for the initial GH odd frequency. On unprobed copies the active GH odd frequency after DG is (p+1/3)/2.

After the sender's local turn apply a common frame U. At reception undo U **before** undoing the local turn. Both filter projectors must rotate together. With a complex frame the negative projector is U P̄ U†, generally different from the conjugate of U P U†. Pool the signed readings before taking ratios.

A partial swap commutes with the same U at both ends. Thus the experiment is equivalent to replacing the GH input in the calculation by its conjugate under U† ⊗ U†. Tracing out a replaced sender commutes with this average. No operation on a bystander is necessary.

* First take U† = R, a uniform [booked chart rotation](../../charts.py) among 60. This leaves three sectors. In the two-site colour space they are the ray Ω on (|11⟩+|22⟩+|33⟩)/√3, the odd subspace and the remaining even subspace. Each becomes uniform within its sector. Indeed the dimension of the commuting algebra is the mean of (tr R)⁴. The rotation classes have sizes 1,15,20,12,12 with traces 3,−1,0,(1+√5)/2,(1−√5)/2. The mean is three, exhausted by these projectors.
* The DH reference signs in these sectors are −1/12, 1/2 and 1/6. A mixture of the first and last with weights 2/3 and 1/3 is blind. To repair it take U† = K R. Independently leave K idle with probability 1/16. Otherwise choose one of the six antipodal axes uniformly and apply six booked π/6 pulses at one end of that axis. On colours K = I−2P for its circular port projector P.
* The Ω return under this kick is |tr(KᵀK)/3|² = 1/9 because P and P̄ are orthogonal. Opposite ports give the same rotated Ω projector. The axis average is rotation invariant. Including idle gives Ω weight 1/16 + (15/16)/9 = 1/6, making that input uniform on the even sector. The even identity is fixed, so the other even input becomes uniform there too. Odd stays uniform. This realizes the full two-copy unitary average on **all** GH inputs. The test checks its action on all 81 matrix units and a direct complex-frame transmission.

Shared randomness, coordinated endpoint settings and inverse bookings are supplied. No free visit is altered. Count the communication interval separately from setting up and reading these filters.

## 2a · Reverse the blind arm

In order GD, GH, GI, DH, DI, HI the averaged unturned gains are

    1/2, 1/4, 1/8, (1+3p)/8, 3(1−p)/16, 1/4.

DI still vanishes at p=1. Send from I at the same initial cut and read D at **six** on a fresh copy. The relevant turns are DG, GH, GI, CD, DE, DG. No earlier D visit can carry this I launch. After the first two turns the DG odd weight is (1+9p)/12 by the swap contraction in the test. CD and DE each halve D's contrast against a fresh uniform colour and commute past GI. Hence the effective DG odd weight just before the two transfers GI, DG is

    p′ = 1/3 + ((1+9p)/12 − 1/3)/4 = (13+9p)/48.

The same two-transfer formula as DH yields **(29+9p)/128**. A direct four-holder calculation with D's two independent bystanders traced out checks all nine I input matrix units at both extreme p values. Linearity covers the entire interval.

Use GD, GH, GI, DH, **ID**, HI for geometry. Retain DI in the original active-price comparison. The six calibrated squared lengths are 1 on the arms and 2+2/√5 between tips. Reference and turned signs need the same multiplicative contrast for each direction, stable through the lottery. Receiver offsets and setting-dependent losses require separate controls. With reference g and absolute error e < g on each sign mean, the mixed mean costs at most e and its true magnitude is at most g/3. Thus squared-distance error is at most 5e/(g−e). For g≥1/8, e=2×10⁻⁵ gives less than .00081, preserving the [three independent directions](colour_ruler.md). This is a required resolution. It gives no optical travel time, proper volume or area response to the GH price.

Run from RER with `.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_frame_average`.
