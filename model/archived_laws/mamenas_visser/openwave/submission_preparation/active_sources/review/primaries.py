"""Compare portable, field-labelled observations against their available original releases."""

import gzip
from hashlib import md5, sha256
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess

import numpy as np
from cosmology import dat


class Equation(HTMLParser):
    expression = ""

    def handle_starttag(self, name, attrs):
        a = dict(attrs)
        if name == "math" and a.get("id") == "S5.E26.m1":
            self.expression = a["alttext"]


def provenance(place, desi, cmb, sloan, include_sloan=True):
    t = place / "tables"
    audit = json.loads((place / "cmb-inputs.json").read_bytes())
    local = {}
    for source, d, prefix, path in [
        ("joint", desi, "base.", t / "joint-likelihood.txt.gz"),
        (
            "CMB",
            cmb,
            "cmb_only-",
            place.parent / "observer_comparisons/cmb_only.txt.gz",
        ),
    ]:
        projected = dat(path)
        assert (
            sha256(gzip.decompress(path.read_bytes())).hexdigest()
            == audit[source]["projected_sha256"]
        )
        for n, (label, checksum) in enumerate(
            sorted(audit[source]["primary_sha256"].items()), 1
        ):
            original = d / (prefix + str(n) + ".txt")
            assert sha256(original.read_bytes()).hexdigest() == checksum
            with original.open() as f:
                cols = next(f).lstrip("#").strip().split()
                needed = [k for k in projected if k != "chain"]
                fields = [cols.index(k) for k in needed]
                if source == "joint":
                    fields += [
                        next(
                            j
                            for j, q in enumerate(cols)
                            if q.startswith("chi2__desi_y3")
                            and q.endswith("desi_bao_all")
                        )
                    ]
                train = np.loadtxt(f, usecols=fields, ndmin=2)
            rows = projected["chain"] == n
            assert all(
                np.array_equal(train[:, i], projected[name][rows])
                for i, name in enumerate(needed)
            )
            if source == "joint":
                assert np.array_equal(train[:, -1], train[:, -2])
            local[label] = (int(sum(rows)), checksum)
    # The original two-coordinate forest likelihood comes from its signed, correlated pair.
    eq = Equation()
    eq.feed((sloan.parent / "desi-lya.html").read_text())
    result = json.loads((t / "desi-lya-2026.json").read_bytes())
    assert (
        sha256(eq.expression.encode()).hexdigest()
        == result["versioned_equation_sha256"]
    )
    vals = re.findall(r"&=([0-9.]+)(?:\\pm\s*([0-9.]+))?", eq.expression)
    assert np.array_equal(
        tuple(map(float, vals[0])), result["DM_over_rd"]
    ) and np.array_equal(tuple(map(float, vals[1])), result["DH_over_rd"])
    assert float(vals[2][0]) == result["correlation"]
    geometry = place.parent / "level202_gateway"
    source = json.loads((geometry / "inputs.json").read_bytes())["source_sha256"]
    project = Path(__file__).resolve().parents[8]
    for relative, hsh in source.items():
        assert sha256((project / relative).read_bytes()).hexdigest() == hsh
        if relative.startswith("oph-model-sim/"):
            bundled = geometry / "reference" / (Path(relative).name + ".txt")
            assert sha256(bundled.read_bytes()).hexdigest() == hsh
    extras = {}
    priors = {}
    if include_sloan:
        meta = json.loads((place / "survey-inputs.json").read_bytes())
        ssvn = json.loads((place / "sloan-repository.json").read_bytes())
        assert len(ssvn) == 16
        for k, meta_svn in ssvn.items():
            raw = (sloan / k).read_bytes()
            assert len(raw) == meta_svn["bytes"]
            assert (
                md5(raw, usedforsecurity=False).hexdigest() == meta_svn["release_md5"]
            )
            assert "/!svn/ver/" in meta_svn["version_resource"]
        for k, src in meta["released_inputs"].items():
            original = sloan / k
            assert (
                original.stat().st_size == src["bytes"]
                and sha256(original.read_bytes()).hexdigest() == src["sha256"]
            )
            if (t / k).exists():
                assert (t / k).read_bytes() == original.read_bytes()
        for label in ("CMB", "CMB_BAO", "CMB_BAOnoLya", "BAOonly_BBN"):
            stem = "base_" + label
            settings = dict(
                tuple(map(str.strip, ln.split("=", 1)))
                for ln in (sloan / (stem + ".inputparams")).read_text().splitlines()
                if "=" in ln and not ln.lstrip().startswith("#")
            )
            config = [
                float(settings["param[" + nm + "]"]) for nm in ("omegak", "w", "mnu")
            ]
            assert config == [0, -1, 0.06]
            assert settings["burn_in"] == "0" and settings["temperature"] == "1"
            blocks = [
                line.split()[2]
                for line in (sloan / (stem + ".likelihoods")).read_text().splitlines()
                if line.strip()
            ]
            assert ("DR16LYAUTO" in blocks) == (label in ("CMB_BAO", "BAOonly_BBN"))
            assert ("Cooke17" in blocks) == (label == "BAOonly_BBN")
            priors[label] = {
                "Omega_k": config[0],
                "w": config[1],
                "sum_mnu_eV": config[2],
                "likelihoods": blocks,
            }
            nm = [
                n.split()[0].rstrip("*")
                for n in (sloan / (stem + ".paramnames")).read_text().splitlines()
                if n.strip()
            ]
            fields = [0, 2 + nm.index("H0"), 2 + nm.index("omegal")]
            p = dat(t / (label + ".txt.gz"))
            counts = []
            for n in range(1, 5):
                cols = np.loadtxt(sloan / f"{stem}_{n}.txt", usecols=fields)
                ix = p["chain"] == n
                counts.append(int(sum(ix)))
                assert all(
                    np.array_equal(d, p[k][ix])
                    for k, d in zip(("weight", "H0", "omegal"), cols.T)
                )
            extras[label] = counts
    return dict(
        primary_Cobaya_files=local,
        matching_Sloan_originals=extras,
        Sloan_configurations=priors,
        source_code_sha256=source,
        published_forest=[
            *result["DM_over_rd"],
            *result["DH_over_rd"],
            result["correlation"],
        ],
    )


def official(repository):
    ref = "88bc21747808ac6acca23d35e8f2c2372a4906e5"
    buf = subprocess.check_output(
        ["git", "-C", str(repository), "show", ref + ":MODELS.md"]
    )
    receipt = json.loads(
        Path(__file__).resolve().parent.parent.joinpath("UPSTREAM.json").read_bytes()
    )
    assert (
        receipt["official_models_sha256"] == sha256(buf).hexdigest()
        and receipt["openwave_head"] == ref
    )
    records = buf.decode().splitlines()
    before, after = buf.decode().split("### Simplest Test per Criterion", 1)
    result = {}
    for i, line in [
        ("19", "Dark matter candidate"),
        ("26", "Gravity: Newton limit (GEM)"),
        ("27", "Gravity: local metric phenomena"),
        ("28", "Cosmology: Λ / cosmic acceleration"),
    ]:
        name = "| " + line + " |"
        test = next(q for q in after.splitlines() if q.startswith(name))
        table = next(q for q in before.splitlines() if q.startswith(name))
        assert table.split("|")[-3].strip() == "🚧"
        pointers = receipt["rows"][i]
        details = records[pointers["public_cell_line"] - 1]
        assert test == records[pointers["test_line"] - 1]
        assert sha256(test.encode()).hexdigest() == pointers["test_line_sha256"]
        assert sha256(details.encode()).hexdigest() == pointers["cell_line_sha256"]
        assert details.startswith(name) and "🚧 [not yet tested]" in details
        result[i] = dict(
            criterion=test.split("|")[2].strip(),
            comparison=table.strip(),
            public_detail_sha256=pointers["cell_line_sha256"],
        )
    return dict(commit=ref, models_sha256=sha256(buf).hexdigest(), official_rows=result)
