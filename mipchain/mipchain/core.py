"""下采样不能抽样：每级必须是块内均值，块的划分还得和上一级严格对齐。构造参数 levels 为不小于 1 的整数，否则抛 ValueError。build(base) 返回各级样本列表，长度逐级减半向上取整；lengths() 返回各级长度；energy(level) 返回该级平方和；block_var(level) 返回该级各块方差列表。边界：base 为空、base 含 NaN、levels 为 0、level 越界、base 长度为奇数，都要给出确定行为；其中前三类抛 ValueError，越界抛 IndexError。硬性能：二十万样本五级构建加求五级能量总耗时不超过 300 毫秒；朴素做法每级重扫原始数组，必然超时。结构性要求：必须维护「上一级样本 + 块内累加器」两张结构，每级只读上一级，不得回头读 base。领域约束：第 1 级每个样本必须等于 base 相邻两项的均值（末项落单时取自身），且各级 energy 必须与按该级样本重算一致。"""


class MipChain:
    """下采样不能抽样：每级必须是块内均值，块的划分还得和上一级严格对齐。构造参数 levels 为不小于 1 的整数，否则抛 ValueError。build(base) 返回各级样本列表，长度逐级减半向上取整；lengths() 返回各级长度；energy(level) 返回该级平方和；block_var(level) 返回该级各块方差列表。边界：base 为空、base 含 NaN、levels 为 0、level 越界、base 长度为奇数，都要给出确定行为；其中前三类抛 ValueError，越界抛 IndexError。硬性能：二十万样本五级构建加求五级能量总耗时不超过 300 毫秒；朴素做法每级重扫原始数组，必然超时。结构性要求：必须维护「上一级样本 + 块内累加器」两张结构，每级只读上一级，不得回头读 base。领域约束：第 1 级每个样本必须等于 base 相邻两项的均值（末项落单时取自身），且各级 energy 必须与按该级样本重算一致。"""

    def __init__(self, levels):
        """构造"""
        raise NotImplementedError

    def build(self, base):
        """构建"""
        raise NotImplementedError

    def lengths(self):
        """各级长度"""
        raise NotImplementedError

    def energy(self, level):
        """级能量"""
        raise NotImplementedError

    def block_var(self, level):
        """块方差"""
        raise NotImplementedError
