"""Exercise scientific rejection independently of file digest checks."""

import unittest

import headline


class TestReplay(unittest.TestCase):
    def setUp(self):
        self.inputs = headline.load()
        self.row = self.inputs["returns"]["trials"][0]

    def reject(self):
        with self.assertRaises(AssertionError):
            headline.replay(self.inputs)

    def test_good(self):
        headline.replay(self.inputs)

    def test_gain(self):
        for phase in self.row["coherent"]["work_by_band"]:
            for arm in phase:
                arm[3] = round(.8 * arm[3])
        self.reject()

    def test_dephased(self):
        self.row["coherent"] = self.row["marked"]
        self.reject()

    def test_conserved_intensity_wrong_channels(self):
        blank, stay, move = self.row["coherent"]["work_by_band"][0]
        blank[1] -= 20000
        stay[1] += 10000
        move[1] += 10000
        self.reject()

    def test_exterior_sharp(self):
        target = self.inputs["records"]["banks"][0]["targets"][0]
        target["untagged"]["outside"] = target["sharp"][0]["outside"]
        self.reject()

    def test_work_omission(self):
        target = self.inputs["records"]["banks"][0]["targets"][0]
        target["untagged"]["signed"] = target["removed"]["signed"]
        self.reject()

    def test_missing_word(self):
        self.inputs["elastic"]["trials"].pop()
        self.reject()


if __name__ == "__main__":
    unittest.main()
