"""体积雾不只有透射衰减，还有内散射；两者必须分开积分，混在一起会偏色。构造参数 density 与 falloff 为正有限数，bands 为不小于 1 的整数，否则抛 ValueError。transmittance(d) 返回透射率，d 非负；scatter(d) 返回累计内散射；total(d) 返回透射加散射且必须为 1；bands() 返回分段数。边界：d 为负、d 为 NaN、density 为 0、bands 为 0，都要给出确定行为；全部抛 ValueError。硬性能：二十万次 total 调用总耗时不超过 200 毫秒；朴素做法逐段累乘累加，必然超时。结构性要求：必须维护「透射率分段表 + 散射分段表」两张表，求值各一次乘加。领域约束：任意距离下 transmittance(d)+scatter(d) 必须严格等于 1。"""


class FogScatter:
    """体积雾不只有透射衰减，还有内散射；两者必须分开积分，混在一起会偏色。构造参数 density 与 falloff 为正有限数，bands 为不小于 1 的整数，否则抛 ValueError。transmittance(d) 返回透射率，d 非负；scatter(d) 返回累计内散射；total(d) 返回透射加散射且必须为 1；bands() 返回分段数。边界：d 为负、d 为 NaN、density 为 0、bands 为 0，都要给出确定行为；全部抛 ValueError。硬性能：二十万次 total 调用总耗时不超过 200 毫秒；朴素做法逐段累乘累加，必然超时。结构性要求：必须维护「透射率分段表 + 散射分段表」两张表，求值各一次乘加。领域约束：任意距离下 transmittance(d)+scatter(d) 必须严格等于 1。"""

    def __init__(self, density, falloff, bands):
        """构造"""
        raise NotImplementedError

    def transmittance(self, d):
        """透射率"""
        raise NotImplementedError

    def scatter(self, d):
        """内散射"""
        raise NotImplementedError

    def total(self, d):
        """总和"""
        raise NotImplementedError

    def bands(self):
        """分段数"""
        raise NotImplementedError

