import math

import pytest

import fogscatter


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


def _g():
    return fogscatter.FogScatter(0.1, 1.0, 16)

CASES = [
    ("trans_one", lambda: abs(_g().transmittance(0.0) - 1.0) < 1e-9),
    ("scatter_zero", lambda: abs(_g().scatter(0.0)) < 1e-9),
    ("total_one", lambda: abs(_g().total(2.0) - 1.0) < 1e-9),
    ("trans_monotone", lambda: _g().transmittance(1.0) >= _g().transmittance(5.0)),
    ("scatter_monotone", lambda: _g().scatter(1.0) <= _g().scatter(5.0)),
    ("trans_range", lambda: 0.0 < _g().transmittance(3.0) <= 1.0),
    ("bands_count", lambda: _g().bands() == 16),
    ("negative_d", lambda: (_g().transmittance(1.0), _raises(lambda: _g().transmittance(-1.0)))[1]),
    ("nan_d", lambda: (_g().transmittance(1.0), _raises(lambda: _g().transmittance(float('nan'))))[1]),
    ("bad_density", lambda: (_g().transmittance(1.0), _raises(lambda: fogscatter.FogScatter(0.0, 1.0, 16)))[1]),
    ("bad_bands", lambda: (_g().transmittance(1.0), _raises(lambda: fogscatter.FogScatter(0.1, 1.0, 0)))[1]),
    ("far_total", lambda: abs(_g().total(1e6) - 1.0) < 1e-6),
    ("deterministic", lambda: (_g().total(2.0) == _g().total(2.0))),
    ("scatter_type", lambda: isinstance(_g().scatter(1.0), float)),
    ("perf_200k", lambda: _under(lambda: [_g().total(float(i % 1000)) for i in range(200000)], 0.2)),]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
