"""Run on synthetic counts. No manuscript inputs are needed."""

import math
from pathlib import Path
import sys
import unittest
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "figures" / "02_diversity"))
from diversity import occurrence, intersections
from render import FIGURES, filename
from scripts.inputs import FILES


class FigureTests(unittest.TestCase):
    def test_sampling_without_replacement(self):
        N = 9
        k = np.array([0, 1, 1, 4, 7, 9])
        matrix = occurrence(N, k, np.arange(N + 1))
        exact = np.array(
            [
                [1 - math.comb(N - v, n) / math.comb(N, n) for v in k]
                for n in range(N + 1)
            ]
        )
        np.testing.assert_allclose(matrix, exact, atol=1e-12)

    def test_habitat_combinations(self):
        values = np.array(
            [[1, 0.5, 0.25, 0], [0, 1, 1, 1], [0.2, 0.3, 0.4, 0.5], [0, 0, 0, 0]]
        )
        masks, cells = intersections(values)
        self.assertEqual(len(cells), 15)
        np.testing.assert_allclose(cells @ masks, values.sum(0))
        self.assertAlmostEqual(cells.sum(), (1 - np.prod(1 - values, axis=1)).sum())
        self.assertAlmostEqual(
            cells[(masks == [False, True, True, True]).all(1)][0],
            1 + 0.8 * 0.3 * 0.4 * 0.5,
        )

    def test_figure_order_and_paths(self):
        keys = [f"F{i}" for i in range(1, 6)] + [f"S{i}" for i in range(1, 13)]
        self.assertEqual(list(FIGURES), keys)
        self.assertEqual(len({filename(k) for k in keys}), len(keys))
        self.assertEqual(
            {Path(p).parts[0] for p in FILES}, {v[0] for v in FIGURES.values()}
        )
        for file, (archive, member) in FILES.items():
            for name in [file, archive, member]:
                self.assertFalse(Path(name).is_absolute())
                self.assertNotIn("..", Path(name).parts)
            self.assertIn(
                Path(file).suffix,
                {".gz", ".csv", ".tsv", ".pdf", ".png", ".json", ".nwk"},
            )
        for folder, _, _ in FIGURES.values():
            self.assertTrue((ROOT / "figures" / folder).is_dir())


if __name__ == "__main__":
    unittest.main()
