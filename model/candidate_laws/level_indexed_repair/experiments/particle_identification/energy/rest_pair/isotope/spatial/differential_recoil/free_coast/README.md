# One measured impulse between two free coasts

**Ada and Bea measured a chamber packet reverse direction.** Its mean velocity was −3.11768727 to −3.11767955 during the first dwell and +3.11767955 to +3.11768727 during the second. The independently measured momentum delivered between them was **6.28312297–6.28313069**. Dividing by the velocity change gives a finite-impulse kinetic inertia of **1.00765767–1.00766140** in chamber units. [Paid notebooks](books.json.gz) · [Exact interval reader](read.py)

### 2a · The five positions

Switch off the pump and remove the central interaction in the commissioned 4,095-bin chamber. Prepare one moving packet with a 63-bin sine envelope. At dwell one apply a spatial phase grating to the entire packet. For each snapshot the position meter weights bin populations by their positions. The five readings below are relative to the launch centre. The phase operation preserves the population in every bin at the kick. [Free chamber and dispersion calibration](../../../../../../../energy_closure/free_modes/README.md) · [Native report acquisition](acquire.py)

| Grating in the interior | Launch | Half dwell | At kick | After half a dwell | After one dwell |
|---|---:|---:|---:|---:|---:|
| Closed | 0 | −1.558842 | −3.117683 | −4.676529 | −6.235371 |
| Half | 0 | −1.558842 | −3.117683 | −3.117683 | −3.117683 |
| Full | 0 | −1.558842 | −3.117683 | −1.558842 | 0 |

An equal two-bin interferometer checks the signed phase step independently. The full grating translates the 8,192 directional Fourier channels by 512 places, a nominal impulse of $2\pi$. For the actual packet, 20,357 counts at gain $2^{35}$ cross the momentum branch edge. Accounting for those counts predicts the delivered impulse. The directional analyzer independently reads −3.141563 before the kick and +3.141563 immediately after. The half grating stops the packet to the spatial meter’s resolution.

### Is the wall supplying the impulse?

On each interior coast the initial, middle and final Fourier momenta agree within **0.0000039**. Moving the same launch envelope beside the wall gives a momentum increase of **5.70454402–5.70455174 before any kick**. An independent bound using the measured launch aperture and the finite hopping range limits the accumulated absolute wall momentum change, including unresolved excursions, to **0.0052** over both interior coasts. [Wall bound and resolution](WALL.md)

Both observers decoded the same readings on complete Level 4 and bounded Level 202. The field evolution, grating, Fourier analyzer, length and dwell standards are supplied chamber instruments. This measures the finite kinetic response of that localized preparation over two separated free flights. The rest mass of an ordinary travelling repair excitation still requires a momentum and motion comparison on that excitation itself. A [second mirror-tagged launch](two_packets/README.md) has a measurably different inertia under the same grating. [Plan](PLAN.md)
