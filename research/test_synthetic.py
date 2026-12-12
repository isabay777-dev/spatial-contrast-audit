"""Exercise the original spatial routines on synthetic lattices only."""
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / 'scripts'))
from baseline import gp, harmonic, inputs, mix, norm, raw, score, setup
from geometry import build, hd, indices
from lockdata import interior


def disk(radius):
    return np.array([(i, j) for i in range(-radius, radius + 1)
                     for j in range(-2 * radius, 2 * radius + 1)
                     if (i + j) % 2 == 0 and abs(i) + abs(j) <= 2 * radius])


class TestReconstruction(unittest.TestCase):
    def setUp(self):
        self.rc = disk(8)
        self.center = np.flatnonzero((self.rc == 0).all(axis=1))[0]
        self.u, self.v = indices(self.rc, self.center, 'interior', 4, 0)
        self.g = np.flatnonzero(hd(self.rc) == 5)
        self.counts = np.zeros((len(self.rc), 13), dtype=int)
        self.counts[:, 0] = 10000
        self.counts[self.rc[:, 1] > 0, 1] = 3

    def prepare(self, counts):
        return setup(inputs(self.rc, counts, self.u, self.v, self.g, self.center))

    def test_disjoint_regions(self):
        self.assertEqual((len(self.u), len(self.g), len(self.v)), (61, 30, 126))
        self.assertEqual(len(np.unique(np.r_[self.u, self.g, self.v])), len(self.rc))
        rc = disk(25)
        masks = interior('sim', 'group', rc)
        self.assertEqual(masks, [m for m in build('sim', 'group', rc) if m['mask'] == 'interior'])
        self.assertGreater(len(masks), 1)
        target, context = set(), set()
        for m in masks:
            dist = hd(rc - rc[m['center']])
            protected = set(np.flatnonzero(dist <= 5))
            self.assertTrue(target.isdisjoint(protected))
            target.update(protected)
            context.update(np.flatnonzero((dist >= 6) & (dist <= 8)))
        self.assertTrue(target.isdisjoint(context))

    def test_hidden_values_cannot_change_any_feature(self):
        before = self.prepare(self.counts)
        altered = self.counts.copy()
        altered[np.r_[self.u, self.g], :] = 0
        altered[np.r_[self.u, self.g], 0] = 1
        after = self.prepare(altered)
        self.assertEqual(before.keys(), after.keys())
        for k in before:
            np.testing.assert_array_equal(before[k], after[k])
        self.assertFalse(np.array_equal(norm(self.counts[self.u]), norm(altered[self.u])))

    def test_left_right_weights(self):
        inputs_ = self.prepare(self.counts)
        y = inputs_['w'] @ norm(self.counts[self.u])
        np.testing.assert_allclose(y, [2., 0., 0., 0.])
        self.assertTrue(np.all(inputs_['w'][self.rc[self.u, 1] == 0] == 0))
        flipped = self.counts.copy()
        flipped[:, 1] = np.where(self.rc[:, 1] < 0, 3, 0)
        np.testing.assert_allclose(inputs_['w'] @ norm(flipped[self.u]), -y)

    def test_constant_surface(self):
        flat = self.counts.copy()
        flat[:, 1:] = 1
        t = self.prepare(flat)
        for method in (harmonic(t), mix(t['d'] ** -2, t['y']), gp(t, 2)[0]):
            np.testing.assert_allclose(t['w'] @ method, 0., atol=1e-12)

    def test_correlated_contrast(self):
        t = self.prepare(self.counts)
        m, cov = gp(t, 2)
        mu, sd, independent = raw(m, np.repeat(cov[None], 4, axis=0), t)
        self.assertGreater(mu[0], 0)
        np.testing.assert_allclose(sd, np.sqrt(t['w'] @ cov @ t['w']) * t['scale'])
        self.assertFalse(np.allclose(sd, independent))

    def test_threshold_and_measured_support(self):
        self.assertEqual(score(1, .2, .3)[1:], (1, 0, 0, 1))
        self.assertEqual(score(1, .2, -.5)[1:], (1, 0, 1, 0))
        self.assertEqual(score(-1, .2, -.5)[1:], (1, 1, 0, 0))
        self.assertEqual(score(1, .5, .3)[1], 0)
        self.assertEqual(score(0, .2, 1.)[1], 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
