import math

import pytest

import tbnorient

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


P = ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0))
UV = ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
UVM = ((0.0, 0.0), (1.0, 0.0), (0.0, -1.0))
UVD = ((0.0, 0.0), (0.0, 0.0), (0.0, 0.0))


def _t():
    return tbnorient.TbnOrient(1e-6)

CASES = [
    ('build_len', lambda: len(_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2])) == 3),
    ('handedness_plus', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _t().handedness())[1] == 1),
    ('handedness_minus', lambda: (_t().build(P[0], P[1], P[2], UVM[0], UVM[1], UVM[2]), _t().handedness())[1] == -1),
    ('normal_unit', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), abs(sum(c * c for c in _t().normal()) - 1.0) < 1e-6)[1]),
    ('orthonormal_true', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _t().orthonormal())[1] is True),
    ('degenerate_false', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _t().degenerate())[1] is False),
    ('degenerate_true', lambda: (_t().build(P[0], P[1], P[2], UVD[0], UVD[1], UVD[2]), _t().degenerate())[1] is True),
    ('degenerate_valid', lambda: (_t().build(P[0], P[1], P[2], UVD[0], UVD[1], UVD[2]), len(_t().tangent()))[1] == 3),
    ('bitangent_direction', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _t().build(P[0], P[1], P[2], UVM[0], UVM[1], UVM[2]))[1] != _t().build(P[0], P[1], P[2], UVM[0], UVM[1], UVM[2])),
    ('nan_point', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _raises(lambda: _t().build((float('nan'), 0.0, 0.0), P[1], P[2], UV[0], UV[1], UV[2])))[1]),
    ('bool_uv', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _raises(lambda: _t().build(P[0], P[1], P[2], UV[0], UV[1], (True, 1.0))))[1]),
    ('before_build', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _raises(lambda: tbnorient.TbnOrient(1e-6).tangent()))[1]),
    ('bad_tol', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]), _raises(lambda: tbnorient.TbnOrient(0.0)))[1]),
    ('deterministic', lambda: (_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]) == _t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]))),
    ('perf_200k', lambda: _under(lambda: [_t().build(P[0], P[1], P[2], UV[0], UV[1], UV[2]) for _ in range(200000)], 0.3)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
