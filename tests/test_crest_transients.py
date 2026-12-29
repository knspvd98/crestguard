import sys
import types

try:
    import xarray  # noqa: F401
except ModuleNotFoundError:
    sys.modules["xarray"] = types.ModuleType("xarray")

import numpy as np
from crest_transients import filters, templates, verify_pairs, win


def test_temporal_null_and_visible_kink():
    t = np.array([-177, -136, -119, -75, -65, -48, -17, -1.0])
    x = np.arange(0, 160, 8.0)
    edges = np.array(
        [(i, j) for i in range(len(t)) for j in range(i + 1, min(i + 4, len(t)))]
    )
    a, w = filters(t, edges, x, np.array([80.0]))
    twins = templates(t, x, 80)
    np.testing.assert_allclose(a @ twins[1], 0, atol=1e-10)
    assert (a @ twins[0] @ w.T)[0, 0] > 0.1
    np.testing.assert_allclose(w @ np.c_[np.ones(len(x)), x], 0, atol=1e-9)
    z = dict(t=t, edges=edges, pairs=np.ones((len(edges), len(x))))
    assert verify_pairs(z, twins) < 1e-4


def test_unseen_event_has_no_effect_and_ties_are_half():
    t = np.arange(-180, -18, 12)
    twins = templates(t, np.arange(10), 5, delay=30)
    assert not twins.any()
    np.testing.assert_array_equal(win([1, 1, 2], [1, 2, 1]), [0.5, 0, 1])
