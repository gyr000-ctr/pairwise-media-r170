import math

import pytest

import fresnelsplit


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


def _f():
    return fresnelsplit.FresnelSplit(1.0, 1.5)

CASES = [
    ("reflect_float", lambda: isinstance(_f().reflect(0.5), float)),
    ("reflect_range", lambda: 0.0 <= _f().reflect(0.5) <= 1.0),
    ("transmit_range", lambda: 0.0 <= _f().transmit(0.5) <= 1.0),
    ("split_sum", lambda: abs(sum(_f().split(0.5)) - 1.0) < 1e-9),
    ("grazing_reflects", lambda: _f().reflect(0.01) > _f().reflect(0.99)),
    ("internal_true", lambda: (_f().total_internal(0.01), isinstance(_f().total_internal(0.01), bool))[1]),
    ("internal_zero_transmit", lambda: (_f().total_internal(0.01), _f().transmit(0.01))[1] == 0.0 or not _f().total_internal(0.01)),
    ("cos_range", lambda: (_f().reflect(0.5), _raises(lambda: _f().reflect(1.5)))[1]),
    ("cos_zero", lambda: (_f().reflect(0.5), _raises(lambda: _f().reflect(0.0)))[1]),
    ("nan_cos", lambda: (_f().reflect(0.5), _raises(lambda: _f().reflect(float('nan'))))[1]),
    ("bad_n", lambda: (_f().reflect(0.5), _raises(lambda: fresnelsplit.FresnelSplit(1.5, 1.5)))[1]),
    ("table_deterministic", lambda: (_f().split(0.3) == _f().split(0.3))),
    ("split_tuple", lambda: len(_f().split(0.5)) == 2),
    ("edge_cos_one", lambda: abs(sum(_f().split(0.999)) - 1.0) < 1e-6),
    ("perf_200k", lambda: _under(lambda: [_f().split((i % 100 + 1) / 101.0) for i in range(200000)], 0.2)),]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
