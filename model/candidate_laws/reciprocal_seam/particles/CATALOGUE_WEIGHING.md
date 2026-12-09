# Observer weighings in the defect catalogue

For the current electric release, observers can look up the primary energy of every complete footprint in each of the three signed Level 202 cuts. The two mass fields distinguish whole rest and active gravitational measurements. [Current catalogue balance and per-ID lookup](defect_weighing/catalogue/README.md#whole-catalogue-weighing-register)

In the archived v3 campaign the configured Atlas and collider readers showed the excess energy and the direct guide inertia of the prepared weak-stock constituents indexed by each complete footprint. Binding energy and intrinsic rest mass of the **whole footprint** are separate fields. A missing measurement is not a zero.

## Indexed readouts

| Board | Complete footprints | Prepared constituent sources |
|---|---:|---:|
| Level 13 patch | 39,823 | 43,540 |
| Level 202 slice | 528,330 | 576,998 |

Join the footprint table to the direct exchange counts by sphere level and strict source offset. The compact energy is $40+30P(\mathrm{odd})$, with the odd counts and issued acquisitions pooled over the listed constituents. Its reference is the vacant cell in the same stationary instrument. It is a per-prepared-stock reading, not a sum or a measurement of the whole footprint. [Stationary comparison](standard_model/LOCAL_REST_WEIGHING.md) · [Birth energy register](BIRTH_ENERGY_REGISTER.md)

For the inertia, pool the four direct odd-exchange count banks on the equivalent ten-port guides. Let $C_{\rm near}$ sum the counts at modes $-1,+1$, $C_{\rm far}$ those at $-2,+2$, and $M$ count the issued experiments per mode across the constituents. The displayed inverse five-point curvature is
\[
I=\frac{12(2\pi/10)^2 M}{10(16 C_{\rm near}-C_{\rm far})}.
\]
The unit belongs to the guide's supplied spacing and clock. It is not calibrated as a bulk mass unit. Both confidence displays use a simultaneous 99% Hoeffding bound across the five detector banks per footprint and all listed footprints. These are simulated acquisitions, not archive samples of the entire released object. [Guide protocol and sign comparisons](LOCAL_GUIDE_REGISTER.md)

## Additional fixture experiments

On selected fixtures a separate colour preparation supplies a measured difference between the separately prepared pair plus single and the colour-singlet triangle, all on copies of the same vacant chamber. The displayed difference uses the three independently recorded seam energies and the sum of their simultaneous error radii. It is relative to those measured preparations, not an asserted breakup threshold, and does not identify the archived weak footprint with the colour assembly. Selected open-exit stationary checks likewise identify their own prepared stock. The main catalogue does not promote either comparison to an intrinsic defect mass. [Colour chamber and records](COLOUR_BINDING.md)

## Static release and audit

The original release used content-addressed gzip shards and a manifest in each catalogue. The historical exporter checks the retained census and writes or verifies only an explicitly chosen archive directory. Those constituent-energy and inertia measurements retain their original preparation and are available in the archived research source. The LDC excitation catalogues use persistent formations extracted from the three electric Level 202 acquisitions at radii 2,582, 3,000 and 7,904. Each run supplies primary and booked electric readings. A constituent or whole-footprint mass requires its own calibrated reading on that preparation. [Electric release and measurements](../RUNS.md)

Rebuild and verify from the RER checkout:

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.particles.catalogue_weighing --archive-output /path/to/private-weighing-archive
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.particles.catalogue_weighing --archive-output /path/to/private-weighing-archive --verify
~~~
