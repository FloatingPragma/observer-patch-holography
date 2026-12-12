from copy import deepcopy
import json
from unittest import TestCase
from .incident_read import HERE, check


class Incident(TestCase):
    def test_waves(self):
        r = json.loads((HERE / "incident.json").read_bytes())
        self.assertEqual(
            check(r), json.loads((HERE / "incident-result.json").read_bytes())
        )
        for bank, j, why in (
            ("settings", 3, "one-record scale"),
            ("rows", 4, "access wave"),
            ("rows", 6, "bridge charge"),
            ("rows", 8, "complete price"),
        ):
            altered = deepcopy(r)
            if bank == "settings":
                altered[bank][0]["meters"][j] += 10000
            else:
                altered[bank][25][j] += 10000
            with self.assertRaisesRegex(ValueError, why):
                check(altered)
