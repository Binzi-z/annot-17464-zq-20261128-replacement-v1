import json
from math import comb
from pathlib import Path
import unittest

class FixtureInputTest(unittest.TestCase):
    def test_local_seed(self):
        uid, data = json.loads(Path("fixture.json").read_text(encoding="utf-8"))
        self.assertTrue(Path("task/PROMPT.txt").read_text(encoding="utf-8").strip())
        if uid == "16745":
            self.assertEqual(data["basis"][-1], data["ambiguous"][-1])
            self.assertNotEqual(data["basis"][1], data["ambiguous"][1])
        elif uid == "17464":
            self.assertEqual(sum(data["bits"]), data["visibleOnes"])
            self.assertEqual(comb(len(data["bits"]), data["visibleOnes"]), data["expectedArrangements"])
        else:
            self.assertEqual(len(set(data["orderedLeaves"])), 2)
            self.assertEqual(data["beforeAncestors"][-1], data["afterAncestors"][-1])
            self.assertNotEqual(data["beforeAncestors"], data["afterAncestors"])
