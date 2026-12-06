"""阴影采样密度要贴到最近接收面，窗口越界必须钳到贴图内而不是丢像素。构造参数 size 为不小于 1 的整数边长，max_dist 为正有限数，否则抛 ValueError。focus(cx, cy, radius) 返回 (x0, y0, x1, y1) 整数窗口，radius 必须为正；texel(radius) 返回每采样覆盖的世界单位；project(x, y) 返回归一化坐标，窗口外返回 None；density(radius) 返回每世界单位采样数。边界：radius 为 0 或负、cx/cy 为 NaN、窗口完全越界、size 为 0，都要给出确定行为；其中前两者与 size 为 0 抛 ValueError，完全越界时 project 返回 None。硬性能：十万次 focus 与 project 交替执行总耗时不超过 200 毫秒；朴素做法每次遍历像素，必然超时。结构性要求：必须维护「窗口索引桶」，投影只做桶内二分，不得扫描贴图。"""

import math
from bisect import bisect_left

# 窗口索引桶缓存：(size, x0, x1) -> 窗口覆盖列的有序纹素索引列表。
# 桶内容只由贴图边长与窗口 x 范围决定，天然不可变，可跨实例共享，
# 相同窗口绝不重复建桶。
_BUCKET_CACHE = {}


def _get_bucket(size, x0, x1):
    """取（或惰性建立）某个窗口 x 范围对应的有序纹素索引桶。"""
    key = (size, x0, x1)
    bucket = _BUCKET_CACHE.get(key)
    if bucket is None:
        bucket = list(range(x0, x1))
        _BUCKET_CACHE[key] = bucket
    return bucket


def _edge_floor(t, size):
    """连续贴图坐标下界：floor 后钳到 [0, size]，inf 一并收敛不抛溢出。"""
    if t <= 0.0:
        return 0
    if t >= size:
        return size
    return math.floor(t)


def _edge_ceil(t, size):
    """连续贴图坐标上界：ceil 后钳到 [0, size]，inf 一并收敛不抛溢出。"""
    if t <= 0.0:
        return 0
    if t >= size:
        return size
    return math.ceil(t)


class ShadowFit:
    """阴影采样密度要贴到最近接收面，窗口越界必须钳到贴图内而不是丢像素。

    世界空间以原点为中心、每条轴跨度 ``max_dist``，线性映射到 ``size × size``
    的纹素贴图。每个 :meth:`focus` 窗口对应一个「窗口索引桶」——窗口覆盖列的
    有序纹素索引列表；:meth:`project` 只在当前桶内二分定位，绝不扫描整张贴图。
    未调用 focus 时，活动窗口默认为整张贴图。
    """

    def __init__(self, size, max_dist):
        """构造：size 为不小于 1 的整数边长，max_dist 为正有限数，否则 ValueError。"""
        if isinstance(size, bool) or not isinstance(size, int) or size < 1:
            raise ValueError("size 必须为不小于 1 的整数")
        if (
            isinstance(max_dist, bool)
            or not isinstance(max_dist, (int, float))
            or not math.isfinite(max_dist)
            or max_dist <= 0
        ):
            raise ValueError("max_dist 必须为正有限数")
        self.size = size
        self.max_dist = float(max_dist)
        # 每世界单位对应的纹素数（世界 → 贴图的线性缩放）
        self._scale = size / self.max_dist
        self._half = self.max_dist / 2.0
        # 默认活动窗口为整张贴图，project 在未 focus 时也有确定语义
        self._active_win = (0, 0, size, size)
        self._active_bucket = _get_bucket(size, 0, size)

    def _check_radius(self, radius):
        """radius 必须为正有限数，否则 ValueError。"""
        if (
            isinstance(radius, bool)
            or not isinstance(radius, (int, float))
            or not math.isfinite(radius)
            or radius <= 0
        ):
            raise ValueError("radius 必须为正有限数")
        return float(radius)

    def focus(self, cx, cy, radius):
        """返回钳制在贴图内的整数窗口 (x0, y0, x1, y1)（半开区间）。

        radius 必须为正；cx/cy 为 NaN 时抛 ValueError。世界窗口两端映射到连续
        贴图坐标后取整并钳到 [0, size]——越界钳制而不是丢像素。窗口完全越界时
        返回贴边空窗口（x0 == x1 或 y0 == y1），其索引桶为空，project 必返 None。
        """
        r = self._check_radius(radius)
        if (
            not isinstance(cx, (int, float))
            or not isinstance(cy, (int, float))
            or math.isnan(cx)
            or math.isnan(cy)
        ):
            raise ValueError("cx/cy 不能为 NaN")
        cx, cy = float(cx), float(cy)
        s, h, n = self._scale, self._half, self.size
        x0 = _edge_floor((cx - r + h) * s, n)
        x1 = _edge_ceil((cx + r + h) * s, n)
        y0 = _edge_floor((cy - r + h) * s, n)
        y1 = _edge_ceil((cy + r + h) * s, n)
        win = (x0, y0, x1, y1)
        self._active_win = win
        # 窗口索引桶：只含窗口覆盖列的有序索引；完全越界时为空列表
        self._active_bucket = _get_bucket(n, x0, x1)
        return win

    def texel(self, radius):
        """每采样覆盖的世界单位：半径世界长度除以该半径下的纹素采样数。"""
        r = self._check_radius(radius)
        n = math.floor(r * self._scale)
        if n < 1:
            n = 1
        return r / n

    def project(self, x, y):
        """把世界坐标投影为当前窗口内的归一化坐标 (u, v)；窗口外返回 None。

        成员判定用未钳制的连续贴图坐标：x 方向只在窗口索引桶内二分，y 方向做
        O(1) 边界判定，均不扫描贴图；完全越界的空桶或贴图外坐标一律返回 None。
        """
        if (
            not isinstance(x, (int, float))
            or not isinstance(y, (int, float))
            or math.isnan(x)
            or math.isnan(y)
        ):
            return None
        x, y = float(x), float(y)
        tx = (x + self._half) * self._scale
        ty = (y + self._half) * self._scale
        # inf 无法落在任何有限窗口内，直接判出界
        if not (math.isfinite(tx) and math.isfinite(ty)):
            return None
        ix, iy = math.floor(tx), math.floor(ty)
        x0, y0, x1, y1 = self._active_win
        if not (y0 <= iy < y1):
            return None
        # 桶内二分：命中才在窗口内，未命中（含完全越界空桶）返回 None
        bucket = self._active_bucket
        pos = bisect_left(bucket, ix)
        if pos >= len(bucket) or bucket[pos] != ix:
            return None
        return ((ix + 0.5) / self.size, (iy + 0.5) / self.size)

    def density(self, radius):
        """每世界单位采样数，与 texel 互为倒数。"""
        r = self._check_radius(radius)
        n = math.floor(r * self._scale)
        if n < 1:
            n = 1
        return n / r
