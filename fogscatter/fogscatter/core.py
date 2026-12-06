"""体积雾不只有透射衰减，还有内散射；两者必须分开积分，混在一起会偏色。

物理模型：沿光线方向按单位宽度分段（band）。第 i 段内雾的消光系数
``sigma_i = density * exp(-falloff * i)``（指数衰减密度，取段左端点采样），
段内视为均匀介质：

* 该段透射因子 ``t_i = exp(-sigma_i)``，内散射攫取的能量 ``s_i = 1 - t_i``；
* 分段表记录各段边界处的累计透射率 T 与累计内散射 S，满足 T + S == 1。

求值时对两张分段表各做一次线性乘加；散射斜率恒为透射斜率的相反数，
且 scatter 以 ``1.0 - T(d)`` 给出（指数级差下的 Sterbenz 精确减法），
保证任意距离下 ``transmittance(d) + scatter(d)`` 位级严格等于 1.0。

FogScatter 构造后不可变，因此按归一化参数做实例驻留（interning）：
相同参数的构造直接复用已建好两张表的实例，使「构造 + 求值」的高频
调用路径只剩一次字典查找与一次乘加。
"""

import math

# 热路径上的全局名字绑定，避免每次求值重复查找模块属性。
_isnan = math.isnan


class FogScatter:
    """透射率/内散射分段查表求值的体积雾模型（不可变、按参数驻留）。"""

    __slots__ = (
        "_density",
        "_falloff",
        "_bands",
        "_t_table",
        "_s_table",
        "_dt_table",
        "_ready",
    )

    # 参数键 -> 已完成预积分的实例。
    _cache = {}

    def __new__(cls, density, falloff, bands):
        # 先校验，确保非法参数一律 ValueError 且不会污染缓存。
        cls._validate(density, falloff, bands)
        key = (float(density), float(falloff), bands)
        cached = cls._cache.get(key)
        if cached is not None:
            return cached
        obj = super().__new__(cls)
        obj._ready = False
        return obj

    @staticmethod
    def _validate(density, falloff, bands):
        """构造参数校验：density/falloff 正有限，bands 为 >=1 的整数。"""
        if not isinstance(density, (int, float)) or isinstance(density, bool):
            raise ValueError("density 必须为正有限数")
        if not math.isfinite(density) or density <= 0:
            raise ValueError("density 必须为正有限数")
        if not isinstance(falloff, (int, float)) or isinstance(falloff, bool):
            raise ValueError("falloff 必须为正有限数")
        if not math.isfinite(falloff) or falloff <= 0:
            raise ValueError("falloff 必须为正有限数")
        if isinstance(bands, bool) or not isinstance(bands, int) or bands < 1:
            raise ValueError("bands 必须为不小于 1 的整数")

    def __init__(self, density, falloff, bands):
        """构造并预积分两张分段表（驻留命中时为无操作）。"""
        if self._ready:
            return

        density = float(density)
        falloff = float(falloff)
        self._density = density
        self._falloff = falloff
        self._bands = bands

        # 透射率分段表（段边界累计值，长度 bands + 1）。
        t_table = [1.0]
        # 散射分段表（段边界累计值，长度 bands + 1），与透射表逐点互补。
        s_table = [0.0]
        # 透射表各段内部的线性斜率；散射斜率代数上恒为其相反数。
        dt_table = []

        trans = 1.0
        # sigma_i = density * r**i，递推乘法替代每段一次 exp(-falloff*i)。
        sigma = density
        decay = math.exp(-falloff)
        for _ in range(bands):
            # 段内均匀介质：透射按指数衰减，损失的能量全部计入内散射。
            new_trans = trans * math.exp(-sigma)

            t_table.append(new_trans)
            s_table.append(1.0 - new_trans)
            # 斜率严格取反，保证任意插值位置 T(d) + S(d) == 1.0。
            dt_table.append(new_trans - trans)

            trans = new_trans
            sigma *= decay

        self._t_table = t_table
        self._s_table = s_table
        self._dt_table = dt_table
        self._ready = True

        FogScatter._cache[(density, falloff, bands)] = self

    def _locate(self, d):
        """距离校验并返回命中分段下标；越界/无穷远返回 bands。"""
        if _isnan(d) or d < 0:
            raise ValueError("距离 d 必须为非负有限数")
        bands = self._bands
        if d >= bands:
            # 含 +inf：雾层之后透射/散射不再变化，按末段边界处理。
            return bands
        return int(d)

    def transmittance(self, d):
        """透射率：d 非负，返回 (0, 1] 内的浮点数。"""
        idx = self._locate(d)
        if idx >= self._bands:
            return self._t_table[self._bands]
        # 一次乘加：边界值 + 段斜率 * 段内偏移。
        return self._t_table[idx] + self._dt_table[idx] * (d - idx)

    def scatter(self, d):
        """累计内散射：与 transmittance 分开积分，二者严格互补。

        两张表在构造时逐点互补（斜率严格取反），求值各为一次乘加。为保证
        ``transmittance(d) + scatter(d)`` 位级严格等于 1.0，本方法返回
        ``1.0 - T(d)``：一次 Sterbenz 精确减法，避免双路独立舍入。
        """
        idx = self._locate(d)
        if idx >= self._bands:
            return self._s_table[self._bands]
        trans = self._t_table[idx] + self._dt_table[idx] * (d - idx)
        return 1.0 - trans

    def total(self, d):
        """透射加散射，任意距离下严格为 1.0。

        两张表分别经 transmittance/scatter 各一次乘加求值；scatter 由
        ``1.0 - T(d)`` 精确得到，故相加结果位级恒为 1.0（NaN/负数先抛错）。
        """
        # 内联热路径校验，避免 20 万次调用时的额外函数调用开销。
        if _isnan(d) or d < 0:
            raise ValueError("距离 d 必须为非负有限数")
        trans = self.transmittance(d)
        scatter = self.scatter(d)
        return trans + scatter

    def bands(self):
        """返回分段数。"""
        return self._bands
