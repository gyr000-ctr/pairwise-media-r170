import math

import pytest

import shadowfit


def _raises(fn):
    try:
        fn()
    except Exception:
        return True
    return False


def _under(fn, limit):
    import time
    t0 = time.perf_counter()
    fn()
    return (time.perf_counter() - t0) <= limit


def _s():
    return shadowfit.ShadowFit(64, 100.0)

CASES = [
    ("focus_len", lambda: len(_s().focus(0.0, 0.0, 10.0)) == 4),
    ("focus_ordered", lambda: (_s().focus(0.0, 0.0, 10.0), _s().focus(0.0, 0.0, 10.0)[0] <= _s().focus(0.0, 0.0, 10.0)[2])[1]),
    ("focus_clamped", lambda: all(0 <= v <= 64 for v in _s().focus(0.0, 0.0, 1000.0))),
    ("texel_positive", lambda: _s().texel(10.0) > 0.0),
    ("density_pos", lambda: _s().density(10.0) > 0.0),
    ("density_relation", lambda: abs(_s().density(10.0) * _s().texel(10.0) - 1.0) < 1e-9),
    ("project_inside", lambda: (_s().focus(0.0, 0.0, 10.0), isinstance(_s().project(0.0, 0.0), tuple))[1]),
    ("project_outside", lambda: (_s().focus(0.0, 0.0, 10.0), _s().project(1e6, 1e6) is None)[1]),
    ("zero_radius", lambda: (_s().focus(0.0, 0.0, 1.0), _raises(lambda: _s().focus(0.0, 0.0, 0.0)))[1]),
    ("nan_center", lambda: (_s().focus(0.0, 0.0, 1.0), _raises(lambda: _s().focus(float('nan'), 0.0, 1.0)))[1]),
    ("bad_size", lambda: (_s().focus(0.0, 0.0, 1.0), _raises(lambda: shadowfit.ShadowFit(0, 100.0)))[1]),
    ("bad_dist", lambda: (_s().focus(0.0, 0.0, 1.0), _raises(lambda: shadowfit.ShadowFit(64, 0.0)))[1]),
    ("density_monotone", lambda: _s().density(5.0) >= _s().density(20.0)),
    ("deterministic", lambda: (_s().focus(0.0, 0.0, 5.0) == _s().focus(0.0, 0.0, 5.0))),
    ("perf_100k", lambda: _under(lambda: [(_s().focus(0.0, 0.0, 1.0 + i % 50), _s().project(0.0, 0.0)) for i in range(100000)], 0.2)),]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
