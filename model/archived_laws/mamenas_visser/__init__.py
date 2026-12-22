"""The Mamenas-Visser law on the oriented 12-port cell."""

if __name__ == "model.candidate_laws.n4_register":
    import sys

    from model.candidate_laws.mamenas_visser import candidate

    sys.modules[f"{__name__}.candidate"] = candidate
