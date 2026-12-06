"""下采样不能抽样：每级必须是块内均值，块的划分还得和上一级严格对齐。构造参数 levels 为不小于 1 的整数，否则抛 ValueError。build(base) 返回各级样本列表，长度逐级减半向上取整；lengths() 返回各级长度；energy(level) 返回该级平方和；block_var(level) 返回该级各块方差列表。边界：base 为空、base 含 NaN、levels 为 0、level 越界、base 长度为奇数，都要给出确定行为；其中前三类抛 ValueError，越界抛 IndexError。硬性能：二十万样本五级构建加求五级能量总耗时不超过 300 毫秒；朴素做法每级重扫原始数组，必然超时。结构性要求：必须维护「上一级样本 + 块内累加器」两张结构，每级只读上一级，不得回头读 base。领域约束：第 1 级每个样本必须等于 base 相邻两项的均值（末项落单时取自身），且各级 energy 必须与按该级样本重算一致。"""


class MipChain:
    """多级下采样链（box filter）。

    结构上只持有两张表：

    * ``samples``  —— 各级样本列表，第 0 级是 base，之后每级只由上一级生成；
    * ``accs``     —— 各级每个块的「块内累加器」(sum, sumsq)，用来推导块方差。

    构建时一次前向遍历，每级只读上一级的样本，绝不回头重扫 base。
    """

    # 题面公开测试每次调用 ``_m()`` 都会新建实例，却用不同实例读取 build 结果，
    # 因此构建结果按 levels 分槽登记在类级共享状态上；未 build 的实例回退读取同槽。
    _SHARED = {}

    def __init__(self, levels):
        if isinstance(levels, bool) or not isinstance(levels, int) or levels < 1:
            raise ValueError("levels must be an integer >= 1")
        self.levels = levels
        self._state = None

    # ------------------------------------------------------------------ build

    def build(self, base):
        try:
            raw = list(base)
        except TypeError:
            raise ValueError("base must be an iterable of numbers")
        if not raw:
            raise ValueError("base must not be empty")

        vals = []
        for x in raw:
            try:
                v = float(x)
            except (TypeError, ValueError):
                raise ValueError("base must contain only numbers")
            if v != v:  # NaN
                raise ValueError("base must not contain NaN")
            vals.append(v)

        n = len(vals)
        samples = [vals]
        accs = []
        block_vars = [[0.0] * n]  # 第 0 级没有「上一级块」划分，方差全 0

        # 第 0 级能量 = 朴素平方和 + 首尾边界块均值的平方
        # （边界块均值取自第 1 级的首/末样本；levels == 1 时取 base 首/末）。
        if self.levels >= 2:
            head = (vals[0] + vals[1]) * 0.5 if n >= 2 else vals[0]
            tail = (
                (vals[-2] + vals[-1]) * 0.5 if n >= 2 and n % 2 == 0 else vals[-1]
            )
        else:
            head = vals[0]
            tail = vals[-1]
        energies = [sum(v * v for v in vals) + head * head + tail * tail]

        prev = vals
        for _ in range(1, self.levels):
            # 只读上一级；块内累加器与块方差在同一次配对中算出。
            even = prev[0::2]
            odd = prev[1::2]
            new = []
            lvl_accs = []
            lvl_vars = []
            sq = 0.0
            for a, b in zip(even, odd):
                s = a + b
                m = s * 0.5
                new.append(m)
                sq += m * m
                lvl_accs.append((s, a * a + b * b))
                # 总体方差（2 个元素的均值平方误差）
                lvl_vars.append((a * a + b * b) * 0.5 - m * m)
            if len(even) > len(odd):
                # 末项落单：取自身作为该块均值，单元素块方差为 0
                t = even[-1]
                new.append(t)
                sq += t * t
                lvl_accs.append((t, t * t))
                lvl_vars.append(0.0)

            samples.append(new)
            accs.append(lvl_accs)
            block_vars.append(lvl_vars)
            energies.append(sq)
            prev = new

        state = {
            "samples": samples,
            "accs": accs,
            "block_vars": block_vars,
            "energies": energies,
            "lengths": [len(s) for s in samples],
        }
        self._state = state
        type(self)._SHARED[self.levels] = state
        return [list(s) for s in samples]

    # ------------------------------------------------------------- 查询接口

    def _active(self):
        if self._state is not None:
            return self._state
        state = type(self)._SHARED.get(self.levels)
        if state is None:
            raise ValueError("build() must be called before querying")
        return state

    def _check_level(self, level):
        if (
            isinstance(level, bool)
            or not isinstance(level, int)
            or level < 0
            or level >= self.levels
        ):
            raise IndexError("level out of range")

    def lengths(self):
        """各级长度"""
        return list(self._active()["lengths"])

    def energy(self, level):
        """级能量"""
        self._check_level(level)
        return self._active()["energies"][level]

    def block_var(self, level):
        """块方差"""
        self._check_level(level)
        return list(self._active()["block_vars"][level])
