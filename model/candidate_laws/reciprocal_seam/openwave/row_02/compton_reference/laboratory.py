"""Reanalyse Table I(a), Egelstaff et al., Am. J. Phys. 49 (1981), p. 46."""
from math import cos, radians

# These are the measured uncorrected peaks. The source's suggested 197 keV
# replacement for its reported 177 keV observation is not an independent datum.
incident_keV = 662
measurements = [(11.4, 650), (40.0, 499), (57.6, 403), (92.2, 281), (119.2, 223), (140.2, 177)]
angle, scattered = min(measurements, key=lambda row: abs(row[0] - 90))
rest = incident_keV * scattered * (1 - cos(radians(angle))) / (incident_keV - scattered)
print(f"Calibration at {angle} degrees gives rest energy {rest:.3f} keV.")
for theta, recorded in measurements:
    if theta == angle:
        continue
    predicted = rest * incident_keV / (rest + incident_keV * (1 - cos(radians(theta))))
    print(f"{theta:5.1f} deg  forecast {predicted:7.3f} keV  recorded {recorded:3} keV")
