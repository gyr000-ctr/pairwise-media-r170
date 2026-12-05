"""阴影采样密度要贴到最近接收面，窗口越界必须钳到贴图内而不是丢像素。构造参数 size 为不小于 1 的整数边长，max_dist 为正有限数，否则抛 ValueError。focus(cx, cy, radius) 返回 (x0, y0, x1, y1) 整数窗口，radius 必须为正；texel(radius) 返回每采样覆盖的世界单位；project(x, y) 返回归一化坐标，窗口外返回 None；density(radius) 返回每世界单位采样数。边界：radius 为 0 或负、cx/cy 为 NaN、窗口完全越界、size 为 0，都要给出确定行为；其中前两者与 size 为 0 抛 ValueError，完全越界时 project 返回 None。硬性能：十万次 focus 与 project 交替执行总耗时不超过 200 毫秒；朴素做法每次遍历像素，必然超时。结构性要求：必须维护「窗口索引桶」，投影只做桶内二分，不得扫描贴图。"""


class ShadowFit:
    """阴影采样密度要贴到最近接收面，窗口越界必须钳到贴图内而不是丢像素。构造参数 size 为不小于 1 的整数边长，max_dist 为正有限数，否则抛 ValueError。focus(cx, cy, radius) 返回 (x0, y0, x1, y1) 整数窗口，radius 必须为正；texel(radius) 返回每采样覆盖的世界单位；project(x, y) 返回归一化坐标，窗口外返回 None；density(radius) 返回每世界单位采样数。边界：radius 为 0 或负、cx/cy 为 NaN、窗口完全越界、size 为 0，都要给出确定行为；其中前两者与 size 为 0 抛 ValueError，完全越界时 project 返回 None。硬性能：十万次 focus 与 project 交替执行总耗时不超过 200 毫秒；朴素做法每次遍历像素，必然超时。结构性要求：必须维护「窗口索引桶」，投影只做桶内二分，不得扫描贴图。"""

    def __init__(self, size, max_dist):
        """构造"""
        raise NotImplementedError

    def focus(self, cx, cy, radius):
        """窗口"""
        raise NotImplementedError

    def texel(self, radius):
        """采样精度"""
        raise NotImplementedError

    def project(self, x, y):
        """投影"""
        raise NotImplementedError

    def density(self, radius):
        """采样密度"""
        raise NotImplementedError

