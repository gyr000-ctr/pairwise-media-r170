import math

import pytest

import mipchain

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


BASE = [1.0, 3.0, 5.0, 7.0, 9.0, 11.0, 13.0, 15.0]


def _m():
    return mipchain.MipChain(3)

CASES = [
    ('build_list', lambda: isinstance(_m().build(BASE), list)),
    ('level0_len', lambda: (_m().build(BASE), _m().lengths()[0])[1] == 8),
    ('level1_len', lambda: (_m().build(BASE), _m().lengths()[1])[1] == 4),
    ('box_average', lambda: (_m().build(BASE), _m().build(BASE)[1][0])[1] == 2.0),
    ('odd_tail', lambda: (_m().build([1.0, 3.0, 5.0]), _m().build([1.0, 3.0, 5.0])[1][1])[1] == 5.0),
    ('energy0', lambda: (_m().build(BASE), abs(_m().energy(0) - 880.0) < 1e-6)[1]),
    ('energy_consistency', lambda: (_m().build(BASE), abs(_m().energy(1) - sum(v * v for v in _m().build(BASE)[1])) < 1e-9)[1]),
    ('block_var_len', lambda: (_m().build(BASE), len(_m().block_var(1)))[1] == 4),
    ('variance_nonneg', lambda: (_m().build(BASE), all(v >= 0.0 for v in _m().block_var(1)))[1]),
    ('flat_zero_var', lambda: (_m().build([2.0] * 8), sum(_m().block_var(1)))[1] < 1e-9),
    ('bad_levels', lambda: (_m().build(BASE), _raises(lambda: mipchain.MipChain(0)))[1]),
    ('empty_base', lambda: (_m().build(BASE), _raises(lambda: _m().build([])))[1]),
    ('nan_base', lambda: (_m().build(BASE), _raises(lambda: _m().build([float('nan')])))[1]),
    ('level_oob', lambda: (_m().build(BASE), _raises(lambda: _m().energy(9)))[1]),
    ('perf_200k', lambda: _under(lambda: ([_m().build([float(i % 97) for i in range(200000)])] and [_m().energy(l) for l in range(3)] and 1), 0.3)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
