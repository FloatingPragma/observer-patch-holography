"""Read the published 2026 DESI joint radial and angular distances from equation (26)."""

import argparse
from html.parser import HTMLParser
from hashlib import sha256
import json
from pathlib import Path
import re
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
URL = "https://arxiv.org/html/2607.27410v3"


class Equation(HTMLParser):
    value = None

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "math" and a.get("id") == "S5.E26.m1":
            self.value = a["alttext"]


def recover(raw):
    parser = Equation()
    parser.feed(raw.decode())
    eq = parser.value
    params = re.findall(
        r"D_\{([MH])\}\(z_\{\\mathrm\{eff\}\}\)/r_\{d\}&=([\d.]+)\\pm\s*([\d.]+)", eq
    )
    rho = re.search(r"\\rho\([^)]*\)&=([\d.]+)", eq)
    if [v[0] for v in params] != ["M", "H"] or not rho:
        raise ValueError("Unrecognized equation")
    return {
        "source": URL + "#S5.E26",
        "versioned_equation_sha256": sha256(eq.encode()).hexdigest(),
        "z": 2.33,
        "DM_over_rd": list(map(float, params[0][1:])),
        "DH_over_rd": list(map(float, params[1][1:])),
        "correlation": float(rho.group(1)),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--html", type=Path)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    if opt.html:
        raw = opt.html.read_bytes()
    else:
        with urlopen(URL, timeout=60) as f:
            raw = f.read()
    res = recover(raw)
    dest = HERE / "tables/desi-lya-2026.json"
    if opt.write and not dest.exists():
        dest.write_text(json.dumps(res, indent=2) + "\n")
    if json.loads(dest.read_bytes()) != res:
        raise ValueError("Released coordinate pair changed")
    print(
        "Reproduced the complete correlated distance pair in DESI Results IV equation (26)."
    )
