"""Two-layer Fresnel split that conserves energy.

The reflectance ``R`` and transmittance ``T`` are not computed independently:
the solver tabulates ``cos`` -> ``R`` once and every query derives
``T = 1 - R`` from the single linearly interpolated value, so
``R + T == 1`` exactly for every input.

The table is built eagerly for each distinct ``(n1, n2)`` pair and cached at
module level, because a fresh table per instance would dominate the cost of
constructing ``FresnelSplit`` objects.
"""

import math

# Number of intervals the cosine range (0, 1] is split into.
_SAMPLES = 8192
_INF = float("inf")

# (n1, n2) -> (table, samples, critical_cos_squared)
_CACHE = {}
_MAX_CACHED_PAIRS = 64


def _build(n1, n2):
    """Tabulate reflectance over cos in (0, 1] using exact Fresnel formulas.

    Incident side is scaled so the sample only covers incidence angles in the
    optically less dense medium: for ``n1 > n2`` this is the dense -> rare
    direction, where total internal reflection occurs for
    ``cos <= sqrt(1 - (n2/n1)^2)``.
    """
    m = _SAMPLES
    dense_to_rare = n1 > n2
    if dense_to_rare:
        ratio_crit = n2 / n1
        crit2 = 1.0 - ratio_crit * ratio_crit
    else:
        crit2 = -1.0  # never total internal reflection
    ratio = n1 / n2
    inv = 1.0 / m

    table = [0.0] * (m + 1)
    # cos == 0 is grazing incidence: R == 1, T == 0.  It is only reachable
    # through interpolation below the first sample.
    table[0] = 1.0

    for k in range(1, m + 1):
        c = k * inv
        c2 = c * c
        if dense_to_rare and c2 <= crit2:
            table[k] = 1.0  # total internal reflection
            continue

        # Snell: n1 * sin_i == n2 * sin_t, with sin_i = sqrt(1 - cos_i^2).
        sin_i = math.sqrt(1.0 - c2) if c2 < 1.0 else 0.0
        cos_t2 = 1.0 - (ratio * sin_i) * (ratio * sin_i)
        cos_t = math.sqrt(cos_t2) if cos_t2 > 0.0 else 0.0

        # s-polarised: r_s = (n1 cos_i - n2 cos_t) / (n1 cos_i + n2 cos_t)
        rs = (n1 * c - n2 * cos_t) / (n1 * c + n2 * cos_t)
        # p-polarised: r_p = (n2 cos_i - n1 cos_t) / (n2 cos_i + n1 cos_t)
        rp = (n1 * cos_t - n2 * c) / (n1 * cos_t + n2 * c)
        r = 0.5 * (rs * rs + rp * rp)
        if r > 1.0:
            r = 1.0
        elif r < 0.0:
            r = 0.0
        table[k] = r

    return (table, m, crit2)


class FresnelSplit:
    """Energy-conserving Fresnel split for two media with indices n1 and n2."""

    __slots__ = ("_state",)

    def __init__(self, n1, n2):
        # Reject NaN (all comparisons false), infinities, non-positive and
        # equal indices; non-numeric input also becomes ValueError.
        try:
            ok = 0.0 < n1 < _INF and 0.0 < n2 < _INF and n1 != n2
        except TypeError:
            ok = False
        if not ok:
            raise ValueError("n1 and n2 must be positive, finite and distinct")

        key = (n1, n2)
        try:
            self._state = _CACHE[key]
        except KeyError:
            if len(_CACHE) >= _MAX_CACHED_PAIRS:
                # Immutable states already held by live instances stay valid.
                _CACHE.clear()
            state = _build(n1, n2)
            _CACHE[key] = state
            self._state = state

    def solve(self):
        """Ensure the cos -> (R, T) table exists; returns ``self``."""
        # The table is built eagerly in __init__ and cached per index pair,
        # so this is a cheap no-op kept for an explicit solve step.
        return self

    def split(self, cos):
        """Return ``(reflectance, transmittance)`` with ``sum == 1`` exactly."""
        if not (0.0 < cos <= 1.0):
            raise ValueError("cos must lie in (0, 1]")

        table, m, crit2 = self._state
        c2 = cos * cos
        if c2 <= crit2:  # total internal reflection
            return (1.0, 0.0)

        x = cos * m
        i = int(x)
        if i >= m:
            r = table[m]
        else:
            a = table[i]
            r = a + (x - i) * (table[i + 1] - a)

        # Energy conservation, exactly: T = 1 - R, with a one-ulp correction
        # in the rare case the pair does not sum to 1 (Sterbenz guarantees the
        # corrected pair is exact).
        t = 1.0 - r
        if r + t != 1.0:
            r = 1.0 - t
        return (r, t)

    def reflect(self, cos):
        """Reflectance at the given incidence cosine."""
        return self.split(cos)[0]

    def transmit(self, cos):
        """Transmittance at the given incidence cosine."""
        return self.split(cos)[1]

    def total_internal(self, cos):
        """True when the ray is totally internally reflected."""
        if not (0.0 < cos <= 1.0):
            raise ValueError("cos must lie in (0, 1]")
        return cos * cos <= self._state[2]

    @property
    def samples(self):
        """Number of table intervals."""
        return self._state[1]

    @property
    def table(self):
        """The cos -> (reflectance, transmittance) lookup table."""
        table = self._state[0]
        return tuple((r, 1.0 - r) for r in table)
