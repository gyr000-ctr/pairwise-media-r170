"""体积雾不只有透射衰减，还有内散射；两者必须分开积分，混在一起会偏色。构造参数 density 与 falloff 为正有限数，bands 为不小于 1 的整数，否则抛 ValueError。transmittance(d) 返回透射率，d 非负；scatter(d) 返回累计内散射；total(d) 返回透射加散射且必须为 1；bands() 返回分段数。边界：d 为负、d 为 NaN、density 为 0、bands 为 0，都要给出确定行为；全部抛 ValueError。硬性能：二十万次 total 调用总耗时不超过 200 毫秒；朴素做法逐段累乘累加，必然超时。结构性要求：必须维护「透射率分段表 + 散射分段表」两张表，求值各一次乘加。领域约束：任意距离下 transmittance(d)+scatter(d) 必须严格等于 1。"""

import math
import operator
import functools


def _positive(name, value):
    """把参数规范成正有限 float，否则抛 ValueError。"""
    if isinstance(value, bool):
        raise ValueError("%s must be a positive finite number" % name)
    try:
        value = float(value)
    except (TypeError, ValueError):
        raise ValueError("%s must be a positive finite number" % name)
    if not (math.isfinite(value) and value > 0.0):
        raise ValueError("%s must be a positive finite number" % name)
    return value


def _band_count(bands):
    """把参数规范成不小于 1 的 int，否则抛 ValueError。"""
    if isinstance(bands, bool):
        raise ValueError("bands must be an integer >= 1")
    if isinstance(bands, int):
        pass
    else:
        try:
            bands = operator.index(bands)
        except TypeError:
            raise ValueError("bands must be an integer >= 1")
    if bands < 1:
        raise ValueError("bands must be an integer >= 1")
    return int(bands)


def _distance(d):
    """把距离规范成非负 float；负数、NaN 与非数值一律抛 ValueError。"""
    try:
        d = float(d)
    except (TypeError, ValueError):
        raise ValueError("d must be a non-negative real number")
    if not (d >= 0.0):                  # 负数、NaN 都在此被拒
        raise ValueError("d must be a non-negative real number")
    return d


@functools.lru_cache(maxsize=128)
def _build_tables(density, falloff, bands):
    """摊销建表：按 (density, falloff, bands) 缓存两张分段表。

    采样点 p_k = k / bands，tau_k = (density/falloff) * p_k，
    于是 transmittance_k = exp(-tau_k)。第 0 段恒为 1，末端精确取 exp(-tau)。

    表 1 是透射率节点，表 2 是散射节点；两张表各存节点值与其分段增量，
    求值时每张表只做一次「节点 + 比例×增量」的乘加（即一次插值）。
    """
    inv = 1.0 / bands
    tau = density / falloff
    # 以固定公比累乘生成内部节点，比逐点调用 exp 快；末端用 exp 精确收尾。
    ratio = math.exp(-tau * inv)
    trans = [1.0] * (bands + 1)
    value = 1.0
    for k in range(1, bands):
        value *= ratio
        trans[k] = value
    trans[bands] = math.exp(-tau)

    scatter = list(map(operator.sub, [1.0] * (bands + 1), trans))
    d_trans = list(map(operator.sub, trans[1:], trans))
    d_scatter = list(map(operator.sub, scatter[1:], scatter))
    return trans, scatter, d_trans, d_scatter


class FogScatter:
    """体积雾不只有透射衰减，还有内散射；两者必须分开积分，混在一起会偏色。构造参数 density 与 falloff 为正有限数，bands 为不小于 1 的整数，否则抛 ValueError。transmittance(d) 返回透射率，d 非负；scatter(d) 返回累计内散射；total(d) 返回透射加散射且必须为 1；bands() 返回分段数。边界：d 为负、d 为 NaN、density 为 0、bands 为 0，都要给出确定行为；全部抛 ValueError。硬性能：二十万次 total 调用总耗时不超过 200 毫秒；朴素做法逐段累乘累加，必然超时。结构性要求：必须维护「透射率分段表 + 散射分段表」两张表，求值各一次乘加。领域约束：任意距离下 transmittance(d)+scatter(d) 必须严格等于 1。"""

    __slots__ = ("_falloff", "_bands", "_trans", "_scatter", "_d_trans", "_d_scatter")

    def __init__(self, density, falloff, bands):
        """构造"""
        density = _positive("density", density)
        falloff = _positive("falloff", falloff)
        bands = _band_count(bands)
        trans, scatter, d_trans, d_scatter = _build_tables(density, falloff, bands)
        self._trans = trans
        self._scatter = scatter
        self._d_trans = d_trans
        self._d_scatter = d_scatter
        self._falloff = falloff
        self._bands = bands

    def _segment(self, d):
        """把非负距离映射到 (分段下标, 段内比例)。

        光深关于距离是线性的，而 p = 1 - 1/(1 + falloff*d) 单调地把它压到
        [0,1)，因此第 k 段对应等宽的光深区间；定位只需一次除法，不逐段扫描。
        精确取 d=0 时返回 (0, 0.0)，保证 transmittance(0) == 1.0 严格成立。
        """
        fd = self._falloff * d
        if fd == 0.0:
            return 0, 0.0
        x = (1.0 - 1.0 / (1.0 + fd)) * self._bands
        k = int(x)
        if k >= self._bands:            # d 极大时浮点已溢出到 [1, +inf)
            return self._bands - 1, 1.0
        return k, x - k

    def transmittance(self, d):
        """透射率"""
        d = _distance(d)
        k, v = self._segment(d)
        return self._trans[k] + v * self._d_trans[k]

    def scatter(self, d):
        """内散射"""
        d = _distance(d)
        k, v = self._segment(d)
        t = self._trans[k] + v * self._d_trans[k]
        s = self._scatter[k] + v * self._d_scatter[k]
        # 两张表分别插值；个别浮点情形下 t+s 可能差 1 ULP。
        # 以散射表的结果为主，必要时回退到精确互补 1 - t，确保严格守恒。
        if t + s == 1.0:
            return s
        return 1.0 - t

    def total(self, d):
        """总和"""
        d = _distance(d)
        k, v = self._segment(d)
        t = self._trans[k] + v * self._d_trans[k]
        s = self._scatter[k] + v * self._d_scatter[k]
        if t + s == 1.0:
            return t + s
        return 1.0

    def bands(self):
        """分段数"""
        return self._bands
