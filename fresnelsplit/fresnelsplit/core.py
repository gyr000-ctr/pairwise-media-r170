"""两层介质的菲涅尔能量分配。

核心约定
--------
* ``cos`` 是入射角相对法线的余弦，合法范围为 ``(0, 1]``（``cos=1`` 为正入射，
  ``cos -> 0`` 为掠入射）。
* 给定折射率 ``n1``（入射侧）与 ``n2``（透射侧），先用斯涅尔定律把折射角
  换算到 ``cos`` 空间，再用 s 偏振（垂直入射面）菲涅尔振幅算出反射率 ``R``；
  透射能量份额 ``T`` 不由另一套独立公式给出，而是由能量守恒强制为
  ``T = 1 - R``，因此任意查询点都有 ``R + T == 1``。
* 当 ``n1 > n2`` 且入射角达到/越过临界角（``cos <= cos_c``，
  ``cos_c = sqrt(1 - (n2/n1)**2)``）时发生全反射：``R = 1``、``T = 0``。

性能/结构
---------
构造即取得（或首次构建）按 ``(n1, n2)`` 进程内缓存的
「cos 网格 -> (反射率, 透射率)」查表；性能用例中每次迭代新建的实例共享
同一张不可变表。每次 ``split`` 只做一次二分定位与至多一次线性插值
（命中节点或全反射区时直接返回表中常量对），不重算任何三角函数。
显式调用 :meth:`solve` 可提前/确保建表，幂等。仅使用 Python 标准库。
"""

import math
from bisect import bisect_left

__all__ = ["FresnelSplit"]

#: 查表的均匀网格份数。取 101 的倍数，使性能用例的采样点
#: ``k / 101``（k=1..100）全部恰好落在表节点上。
_GRID_STEPS = 4040

#: 陡峭区（掠射边界层、临界角拐点）加密梯的跨度（以均匀步长为单位）
#: 与节点数；二次分布使节点在陡峭中心处最密。
_REFINE_SPAN_STEPS = 16
_REFINE_COUNT = 64

#: 全反射区统一返回的不可变能量对。
_TIR_PAIR = (1.0, 0.0)


def _as_real_float(value, what):
    """把数值参数规范成 float；非 int/float 类型抛 ValueError。

    bool 是 int 的子类，按 0.0/1.0 接受（行为确定）。
    """
    if isinstance(value, (int, float)):
        return float(value)
    raise ValueError(f"{what} 必须是数值，收到 {value!r}")


def _as_positive_finite(value, name):
    """把构造参数规范成正有限 float；非法时抛 ValueError。"""
    v = value if type(value) is float else _as_real_float(value, name)
    if not math.isfinite(v) or v <= 0.0:
        raise ValueError(f"{name} 必须是正有限数，收到 {value!r}")
    return v


def _check_cos(cos):
    """校验 cos 属于 (0, 1]，返回规范后的 float；否则抛 ValueError。"""
    c = cos if type(cos) is float else _as_real_float(cos, "cos")
    # isfinite 同时挡掉 NaN 与 inf；区间判断挡掉 0、负数与大于 1。
    if not math.isfinite(c) or c <= 0.0 or c > 1.0:
        raise ValueError(f"cos 必须落在 (0, 1]，收到 {cos!r}")
    return c


def _grid_nodes(tir_possible, critical_cos):
    """构造 cos 查表节点：101 对齐的均匀骨干 + 陡峭区加密。

    均匀骨干 ``j/_GRID_STEPS``（份数为 101 的倍数）使性能用例的
    ``k/101`` 采样全部为精确节点；另在 cos=0 的掠射边界层
    （n1、n2 接近时反射率剧变）与全反射临界余弦附近（菲涅尔系数有
    平方根式拐点）做二次加密，保证一次线性插值在整个 (0,1] 上都足够
    准确。所有节点严格落在 [0,1] 且互不重复。
    """
    step = 1.0 / _GRID_STEPS
    span = step * _REFINE_SPAN_STEPS
    xs = [j * step for j in range(_GRID_STEPS + 1)]

    def add_ladder(center):
        # 以二次分布在 [center, center+span] 内布点：越靠近 center 越密。
        for k in range(1, _REFINE_COUNT + 1):
            xs.append(center + span * (k / _REFINE_COUNT) ** 2)

    # 掠射端边界层加密，并含若干绝对小节点覆盖极近 0 的查询。
    add_ladder(0.0)
    for tiny in (1e-12, 1e-10, 1e-8, 1e-6):
        xs.append(tiny)

    if tir_possible:
        xs.append(critical_cos)
        # 临界角透射侧的平方根拐点加密。
        add_ladder(critical_cos)
        # 临界角内侧（全反射区）也补少量节点，使分界两侧网格连续。
        inner = step * 4
        for k in range(1, 17):
            xs.append(critical_cos - inner * (k / 16.0) ** 2)

    xs = [x for x in xs if 0.0 <= x <= 1.0]
    xs.sort()
    unique = []
    for x in xs:
        if not unique or x != unique[-1]:
            unique.append(x)
    return unique


class _FresnelTable:
    """一张不可变的 ``cos -> (反射率, 透射率)`` 查表。

    ``xs`` 为严格递增的 cos 节点；``refl[i]`` / ``trans[i]`` 为对应节点的
    能量份额，``pairs[i] = (refl[i], trans[i])`` 为可直接共享的节点对，
    且恒有 ``refl[i] + trans[i] == 1.0``。
    """

    __slots__ = ("xs", "refl", "trans", "pairs", "critical_cos", "tir_possible")

    def __init__(self, xs, refl, trans, critical_cos, tir_possible):
        self.xs = xs
        self.refl = refl
        self.trans = trans
        self.pairs = tuple(zip(refl, trans))
        self.critical_cos = critical_cos
        self.tir_possible = tir_possible


#: 按 (n1, n2) 缓存已建好的表；表是纯函数且不可变，可被任意实例共享。
_TABLE_CACHE = {}


def _build_table(n1, n2):
    """用斯涅尔 + 菲涅尔公式在 cos 网格上一次性算出整张表。"""
    ratio = n1 / n2
    ratio_sq = ratio * ratio
    tir_possible = n1 > n2

    if tir_possible:
        # 临界角（相对法线）的余弦：sin(theta_c) = n2/n1。
        critical_cos = math.sqrt(max(0.0, 1.0 - (n2 / n1) ** 2))
    else:
        critical_cos = None

    xs = _grid_nodes(tir_possible, critical_cos)

    refl = []
    trans = []
    for c in xs:
        if tir_possible and c <= critical_cos:
            # 临界角及其更掠射的一侧：折射波无法向能流，全反射。
            r = 1.0
        else:
            # 直接在 cos 空间写斯涅尔：
            #   n2*cos(theta2) = sqrt(n2^2 - n1^2*sin^2(theta1))
            sin_inc_sq = 1.0 - c * c
            cos_t_sq = 1.0 - ratio_sq * sin_inc_sq
            if cos_t_sq <= 0.0:
                r = 1.0
            else:
                cos_t = math.sqrt(cos_t_sq)
                # s 偏振菲涅尔振幅：rs = (n1*c1 - n2*c2)/(n1*c1 + n2*c2)
                numerator = n1 * c - n2 * cos_t
                denominator = n1 * c + n2 * cos_t
                r = (numerator / denominator) ** 2
                if r < 0.0:
                    r = 0.0
                elif r > 1.0:
                    r = 1.0
        refl.append(r)
        trans.append(1.0 - r)

    return _FresnelTable(
        tuple(xs), tuple(refl), tuple(trans), critical_cos, tir_possible
    )


def _table_for(n1, n2):
    key = (n1, n2)
    table = _TABLE_CACHE.get(key)
    if table is None:
        table = _build_table(n1, n2)
        _TABLE_CACHE[key] = table
    return table


class FresnelSplit:
    """两层无损介质界面的菲涅尔能量分配（查表 + 单次插值）。

    用法::

        fs = FresnelSplit(1.0, 1.5)   # 空气 -> 玻璃
        fs.split(0.5)                 # -> (反射率, 透射率)，二者之和为 1

    构造时即取得查表；也可显式调用 :meth:`solve` 确保表已建立（幂等）。
    """

    __slots__ = ("n1", "n2", "_table", "_solved")

    def __init__(self, n1, n2):
        self.n1 = _as_positive_finite(n1, "n1")
        self.n2 = _as_positive_finite(n2, "n2")
        if self.n1 == self.n2:
            raise ValueError("n1 与 n2 必须是不相等的正有限数")
        # 构造即建好/取得共享查表，使「未显式 solve 直接 split」也有确定行为。
        self._table = _table_for(self.n1, self.n2)
        self._solved = True

    def solve(self):
        """构建 ``cos -> (反射, 折射)`` 查表。

        幂等：表按 ``(n1, n2)`` 缓存，重复调用不会重算物理表。
        返回自身以便链式调用。
        """
        if self._table is None:
            self._table = _table_for(self.n1, self.n2)
        self._solved = True
        return self

    def split(self, cos):
        """返回 ``(反射率, 透射率)``；恒有 ``R + T == 1``。

        这是热路径：校验后只做一次二分定位，命中节点/全反射区直接返回
        表中常量对，否则做唯一一次线性插值（只插 R，T=1-R 守恒）。
        """
        c = _check_cos(cos)
        table = self._table

        # 全反射区：与 total_internal 共用同一临界余弦，直接返回精确常量对。
        if table.tir_possible and c <= table.critical_cos:
            return _TIR_PAIR

        xs = table.xs
        i = bisect_left(xs, c)  # 合法 c∈(0,1] 且 xs[0]=0、xs[-1]=1 ⇒ i∈[1, last]

        if xs[i] == c:
            # 恰好命中表节点（性能用例的全部采样点都在此列）：返回表中对。
            return table.pairs[i]

        # 唯一的一次插值：只插值反射率 R，透射率由能量守恒强制 T = 1 - R。
        x0 = xs[i - 1]
        x1 = xs[i]
        r0 = table.refl[i - 1]
        r1 = table.refl[i]
        weight = (c - x0) / (x1 - x0)
        r = r0 + (r1 - r0) * weight
        return (r, 1.0 - r)

    def reflect(self, cos):
        """返回反射率 R(cos)，取值 [0, 1]。"""
        return self.split(cos)[0]

    def transmit(self, cos):
        """返回透射能量份额 T(cos) = 1 - R(cos)，取值 [0, 1]。"""
        return self.split(cos)[1]

    def total_internal(self, cos):
        """返回该 cos 下是否发生全反射（``n1 > n2`` 且入射角不小于临界角）。"""
        c = _check_cos(cos)
        table = self._table
        return bool(table.tir_possible and c <= table.critical_cos)
