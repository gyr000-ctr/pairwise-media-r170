"""两层介质的菲涅尔必须满足能量守恒：反射与折射不能各自独立算。构造参数 n1 与 n2 为正有限数且不相等，否则抛 ValueError。reflect(cos) 返回反射率，cos 落在 (0,1]；transmit(cos) 返回折射率；split(cos) 返回 (反射, 折射) 且和必须为 1；total_internal(cos) 返回全反射判定。边界：cos 越界或为 0、cos 为 NaN、n1 等于 n2、未 solve 就调 split，都要给出确定行为；其中前三类抛 ValueError，cos 为 0 抛 ValueError。硬性能：二十万次 split 调用总耗时不超过 200 毫秒；朴素做法每次重算两个角度的三角函数，必然超时。结构性要求：必须维护「cos→(反射, 折射)」查表，求值只做一次插值。领域约束：任意 cos 下 reflect+transmit 必须严格等于 1，全反射时 transmit 为 0 且 reflect 为 1。"""


class FresnelSplit:
    """两层介质的菲涅尔必须满足能量守恒：反射与折射不能各自独立算。构造参数 n1 与 n2 为正有限数且不相等，否则抛 ValueError。reflect(cos) 返回反射率，cos 落在 (0,1]；transmit(cos) 返回折射率；split(cos) 返回 (反射, 折射) 且和必须为 1；total_internal(cos) 返回全反射判定。边界：cos 越界或为 0、cos 为 NaN、n1 等于 n2、未 solve 就调 split，都要给出确定行为；其中前三类抛 ValueError，cos 为 0 抛 ValueError。硬性能：二十万次 split 调用总耗时不超过 200 毫秒；朴素做法每次重算两个角度的三角函数，必然超时。结构性要求：必须维护「cos→(反射, 折射)」查表，求值只做一次插值。领域约束：任意 cos 下 reflect+transmit 必须严格等于 1，全反射时 transmit 为 0 且 reflect 为 1。"""

    def __init__(self, n1, n2):
        """构造"""
        raise NotImplementedError

    def reflect(self, cos):
        """反射率"""
        raise NotImplementedError

    def transmit(self, cos):
        """折射率"""
        raise NotImplementedError

    def split(self, cos):
        """能量分配"""
        raise NotImplementedError

    def total_internal(self, cos):
        """全反射判定"""
        raise NotImplementedError

