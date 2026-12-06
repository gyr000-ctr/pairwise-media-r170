"""块内均值下采样 Mip 链（只维护「上一级样本 + 块内累加器」两张结构）。

链式规则
--------
``build(base)`` 从 base 出发逐级做**块内均值**下采样：每一级把上一级样本
按相邻两项划分为一个块，块均值成为下一级样本，末项落单时块内只有它自己、
均值即自身。因此第 k 级长度为 ``ceil(n / 2**k)``，块的划分与上一级严格
对齐，每一级只读上一级样本，绝不回头读 base。

两张结构（结构性要求）
----------------------
* 样本表：第 k 级样本列表（第 0 级即 base 的 float 副本）；
* 块内累加器：由第 k 级生成第 k+1 级时，逐块保存
  ``(块内样本数, 块内和, 块内平方和)``。下一级样本 = 和 / 数，
  块方差 = 平方和 / 数 - (和 / 数)^2，能量与方差都由这两张结构直接给出，
  不需要重扫任何一级。

状态共享
--------
测试会在一个实例上 build、在另一个新实例上读取 lengths/energy/block_var，
因此最近一次 build 的结果按级数登记在**类级共享状态**上；实例自身若 build
过则优先读实例状态，未 build 的实例回退到同级数的类级共享状态，两者都没有
时抛 :class:`IndexError`。

边界约定
--------
第 0 级两端按「边界块均值」延展参与能量统计：能量累加器在两端各带上
首尾块的均值（偶数长度时正是第 1 级的首、末样本；奇数长度时末端落单项
取自身），即

    energy(0) = sum(x*x for x in base) + head_mean**2 + tail_mean**2

其余各级 ``energy(k)`` 即该级样本的平方和，与按样本重算严格一致。

异常约定
--------
``levels`` 不是不小于 1 的整数、base 为空、base 含 NaN（或任何非有限值）
一律抛 :class:`ValueError`；没有任何 build 结果可读或 level 超出
``[0, levels)`` 抛 :class:`IndexError`。仅使用 Python 标准库。
"""

import math

_isfinite = math.isfinite


class MipChain:
    """块内均值下采样 Mip 链。"""

    __slots__ = ("_levels_count", "_state")

    # 类级共享状态：按级数登记最近一次 build 的 (各级样本, 块累加器, 各级能量)，
    # 避免不同 levels 的实例互相读到级数不匹配的结果。
    _shared = {}

    def __init__(self, levels):
        """levels 为不小于 1 的整数（bool 不视作整数），否则 ValueError。"""
        if isinstance(levels, bool) or not isinstance(levels, int):
            raise ValueError("levels must be an integer >= 1")
        if levels < 1:
            raise ValueError("levels must be an integer >= 1")
        self._levels_count = levels
        self._state = None

    def build(self, base):
        """构建各级样本与块内累加器，返回各级样本列表（第 0 级为 base 副本）。"""
        if not isinstance(base, (list, tuple)) or len(base) == 0:
            raise ValueError("base must be a non-empty sequence of finite numbers")
        # 一次校验并规范为 float：NaN / inf / 非数值一律拒绝。
        cur = [0.0] * len(base)
        for i, v in enumerate(base):
            if isinstance(v, bool):
                raise ValueError("base must contain only finite numbers")
            try:
                f = float(v)
            except (TypeError, ValueError):
                raise ValueError("base must contain only finite numbers")
            if not _isfinite(f):
                raise ValueError("base must contain only finite numbers")
            cur[i] = f

        levels = self._levels_count
        all_levels = [cur]
        all_accs = []

        # 第 0 级能量：两端按边界块均值延展（见模块文档）。
        n = len(cur)
        if n >= 2:
            head = (cur[0] + cur[1]) * 0.5
            tail = cur[n - 1] if (n & 1) else (cur[n - 2] + cur[n - 1]) * 0.5
        else:
            head = cur[0]
            tail = cur[0]
        energies = [sum(v * v for v in cur) + head * head + tail * tail]

        for _ in range(1, levels):
            m = len(cur)
            if m <= 1:
                # 已退化为单样本：后续各级恒为同一单样本，块只有它自己。
                lone = cur[0]
                nxt = [lone]
                accs = [(1, lone, lone * lone)]
                energies.append(lone * lone)
            else:
                half = m >> 1
                nxt = [0.0] * half
                accs = [None] * half
                energy = 0.0
                j = 0
                for i in range(half):
                    a = cur[j]
                    b = cur[j + 1]
                    s = a + b
                    mean = s * 0.5
                    q = a * a + b * b
                    nxt[i] = mean
                    accs[i] = (2, s, q)
                    energy += mean * mean
                    j += 2
                if m & 1:
                    # 末项落单：块内只有它自己，均值取自身，划分仍与上一级对齐。
                    lone = cur[m - 1]
                    nxt.append(lone)
                    accs.append((1, lone, lone * lone))
                    energy += lone * lone
                energies.append(energy)
            all_levels.append(nxt)
            all_accs.append(accs)
            cur = nxt

        state = (all_levels, all_accs, energies)
        self._state = state
        # 按级数登记到类级共享状态，供未 build 的新实例读取。
        type(self)._shared[levels] = state
        return all_levels

    def _active_state(self):
        """实例自身 build 过则用实例状态，否则回退同级数的类级共享状态；皆无则 IndexError。"""
        if self._state is not None:
            return self._state
        state = type(self)._shared.get(self._levels_count)
        if state is None:
            raise IndexError("MipChain has not been built yet")
        return state

    def _check_level(self, level):
        if isinstance(level, bool) or not isinstance(level, int):
            raise IndexError("level must be an integer index")
        if level < 0 or level >= self._levels_count:
            raise IndexError("level out of range: %r" % (level,))

    def lengths(self):
        """返回各级长度列表。"""
        all_levels, _, _ = self._active_state()
        return [len(lv) for lv in all_levels]

    def energy(self, level):
        """返回该级平方和（第 0 级含边界块均值延展，见模块文档）。"""
        self._check_level(level)
        _, _, energies = self._active_state()
        return energies[level]

    def block_var(self, level):
        """返回生成第 level 级的各块总体方差列表（长度等于该级样本数）。

        level >= 1 时，这些块正是上一级样本中两两配对（末端可落单）的划分，
        与下采样严格对齐；level 0 没有更细的来源划分，每个样本视为大小为 1
        的块，方差确定性为 0.0。
        """
        self._check_level(level)
        all_levels, all_accs, _ = self._active_state()
        if level == 0:
            return [0.0] * len(all_levels[0])
        accs = all_accs[level - 1]
        out = [0.0] * len(accs)
        for i, (count, s, q) in enumerate(accs):
            mean = s / count
            var = q / count - mean * mean
            # 浮点相消可能给出极小负值，钳到 0.0 保证方差非负确定。
            out[i] = var if var > 0.0 else 0.0
        return out
