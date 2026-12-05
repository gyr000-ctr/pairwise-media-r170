"""UV 镜像会把切线基翻手性：必须判出手性并让副切线跟着翻。构造参数 tol 为正有限数退化容差，否则抛 ValueError。build(p0, p1, p2, uv0, uv1, uv2) 返回 (T, B, N)；tangent() 与 normal() 返回已建向量；handedness() 返回 +1 或 -1；orthonormal() 返回是否正交单位；degenerate() 返回是否退化。边界：UV 面积为 0、点含 NaN、UV 坐标为布尔、未 build 就取 tangent，都要给出确定行为；其中 UV 面积为 0 走退化分支不抛错，含 NaN 抛 ValueError。硬性能：二十万次 build 总耗时不超过 300 毫秒；朴素做法每次重求逆，必然超时。结构性要求：必须维护「UV 导数四分量 + 手性标记」两张结构，一次求出不重复求逆。领域约束：镜像 UV（交换 v1 与 v2 的 v 分量）必须使 handedness 变为 -1 且 B 与常规情况方向相反。"""


class TbnOrient:
    """UV 镜像会把切线基翻手性：必须判出手性并让副切线跟着翻。构造参数 tol 为正有限数退化容差，否则抛 ValueError。build(p0, p1, p2, uv0, uv1, uv2) 返回 (T, B, N)；tangent() 与 normal() 返回已建向量；handedness() 返回 +1 或 -1；orthonormal() 返回是否正交单位；degenerate() 返回是否退化。边界：UV 面积为 0、点含 NaN、UV 坐标为布尔、未 build 就取 tangent，都要给出确定行为；其中 UV 面积为 0 走退化分支不抛错，含 NaN 抛 ValueError。硬性能：二十万次 build 总耗时不超过 300 毫秒；朴素做法每次重求逆，必然超时。结构性要求：必须维护「UV 导数四分量 + 手性标记」两张结构，一次求出不重复求逆。领域约束：镜像 UV（交换 v1 与 v2 的 v 分量）必须使 handedness 变为 -1 且 B 与常规情况方向相反。"""

    def __init__(self, tol):
        """构造"""
        raise NotImplementedError

    def build(self, p0, p1, p2, uv0, uv1, uv2):
        """构建"""
        raise NotImplementedError

    def tangent(self):
        """切线"""
        raise NotImplementedError

    def normal(self):
        """法线"""
        raise NotImplementedError

    def handedness(self):
        """手性"""
        raise NotImplementedError

    def orthonormal(self):
        """是否正交"""
        raise NotImplementedError

    def degenerate(self):
        """是否退化"""
        raise NotImplementedError
