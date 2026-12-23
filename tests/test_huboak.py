import numpy as np
from huboak import OAKQ, OAKS, roundtrip_rel_err


def test_oakq_nan_preservation_and_roundtrip():
    rng = np.random.default_rng(123)
    tr = rng.normal(size=200)
    for star in (False, True):
        q = OAKQ(tr, star=star)
        x = np.array([tr.min(), 0.0, np.nan, tr.max()])
        z = q(x)
        assert np.isnan(z[2])
        assert np.all(np.isfinite(z[[0, 1, 3]]))
        back = q.inverse(z)
        assert np.isnan(back[2])
        assert roundtrip_rel_err(x[[0, 1, 3]], back[[0, 1, 3]]) < 1e-11


def test_degenerate_constant_and_scale():
    const = np.full(100, 7.5)
    q = OAKQ(const)
    s = OAKS(const)
    assert np.all(np.isfinite(q(const)))
    assert np.all(np.isfinite(s(const)))

    scaled = np.random.default_rng(7).normal(loc=1e6, scale=1e4, size=150)
    q_s = OAKQ(scaled, star=True)
    s_s = OAKS(scaled)
    assert np.all(np.isfinite(q_s(scaled)))
    assert np.all(np.isfinite(s_s(scaled)))
