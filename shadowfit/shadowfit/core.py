"""阴影采样密度要贴到最近接收面，窗口越界必须钳到贴图内而不是丢像素。

阴影贴图为 size x size 纹素，覆盖世界方块 [-max_dist, +max_dist]^2。
focus 把以 (cx, cy) 为心、radius 为半径的接收面窗口聚焦到贴图，窗口越界时
钳制到 [0, size] 而不是丢像素；完全越界则退化为零面积窗口，project 对一切
点返回 None。所有 focus 过的窗口都登记进「窗口索引桶」：桶键为窗口左列 x0
（有序数组），桶内记录 (y0, x1, y1) 按元组有序；相同窗口只登记一次。
project 先在桶键上二分定位桶，再在桶内二分定位记录，全程不扫描贴图。
"""

import math
from bisect import bisect_left, insort

_floor = math.floor
_ceil = math.ceil
_isfinite = math.isfinite
_bisect_left = bisect_left
_insort = insort


class ShadowFit:
    """聚焦阴影贴图的采样密度拟合器。"""

    __slots__ = ("size", "max_dist", "_span", "_scale", "_keys",
                 "_buckets", "_window")

    def __init__(self, size, max_dist):
        """size 为不小于 1 的整数边长，max_dist 为正有限数，否则 ValueError。"""
        if type(size) is not int or size < 1:
            raise ValueError("size must be an integer >= 1")
        if isinstance(max_dist, bool) or not isinstance(
                max_dist, (int, float)):
            raise ValueError("max_dist must be a positive finite number")
        dist = float(max_dist)
        if not _isfinite(dist) or dist <= 0.0:
            raise ValueError("max_dist must be a positive finite number")

        self.size = size
        self.max_dist = dist
        span = 2.0 * dist
        self._span = span
        # 世界坐标 -> 连续纹素坐标的缩放因子
        self._scale = size / span

        # 窗口索引桶：_keys 为有序桶键（窗口左列 x0），
        # _buckets[x0] 为按 (y0, x1, y1) 有序的记录列表
        self._keys = [0]
        self._buckets = {0: [(0, size, size)]}
        # 未聚焦时默认窗口为整张贴图
        self._window = (0, 0, size, size)

    def focus(self, cx, cy, radius):
        """返回聚焦窗口 (x0, y0, x1, y1) 整数纹素坐标，越界钳制而非丢像素。"""
        r = float(radius)
        if not _isfinite(r) or r <= 0.0:
            raise ValueError("radius must be a positive finite number")
        # NaN 不等于自身，无需额外 isnan 调用
        if cx != cx or cy != cy:
            raise ValueError("center must not be NaN")

        n = self.size
        scale = self._scale
        md = self.max_dist

        # 世界窗口边界 -> 连续纹素坐标，floor/ceil 前先钳制（inf 安全）
        v = (cx - r + md) * scale
        x0 = 0 if v <= 0.0 else (n if v >= n else _floor(v))
        v = (cx + r + md) * scale
        x1 = 0 if v <= 0.0 else (n if v >= n else _ceil(v))
        v = (cy - r + md) * scale
        y0 = 0 if v <= 0.0 else (n if v >= n else _floor(v))
        v = (cy + r + md) * scale
        y1 = 0 if v <= 0.0 else (n if v >= n else _ceil(v))

        # 登记进窗口索引桶：桶键二分插入，桶内二分定位；相同窗口去重
        rec = (y0, x1, y1)
        buckets = self._buckets
        rows = buckets.get(x0)
        if rows is None:
            _insort(self._keys, x0)
            rows = [rec]
            buckets[x0] = rows
        else:
            i = _bisect_left(rows, rec)
            if i >= len(rows) or rows[i] != rec:
                rows.insert(i, rec)

        win = (x0, y0, x1, y1)
        self._window = win
        return win

    def texel(self, radius):
        """每采样覆盖的世界单位：整条贴图边长贴合窗口直径 2*radius。"""
        r = float(radius)
        if not _isfinite(r) or r <= 0.0:
            raise ValueError("radius must be a positive finite number")
        return 2.0 * r / self.size

    def project(self, x, y):
        """返回归一化坐标 (nx, ny)；窗口外（含完全越界、未聚焦）返回 None。"""
        x0, y0, x1, y1 = self._window
        # 完全越界的窗口退化为零面积，任何点都不在其中
        if x0 == x1 or y0 == y1:
            return None

        span = self._span
        nx = (x + self.max_dist) / span
        ny = (y + self.max_dist) / span
        # NaN 比较恒为 False，同样确定性地落到 None
        if not (0.0 <= nx <= 1.0 and 0.0 <= ny <= 1.0):
            return None

        n = self.size
        tx = nx * n
        ty = ny * n

        # 只走索引桶：桶键二分 -> 桶内二分，不扫描贴图
        keys = self._keys
        rows = self._buckets[keys[_bisect_left(keys, x0)]]
        _, rx1, ry1 = rows[_bisect_left(rows, (y0, x1, y1))]

        if x0 <= tx <= rx1 and y0 <= ty <= ry1:
            return (nx, ny)
        return None

    def density(self, radius):
        """每世界单位采样数，与 texel 互为倒数。"""
        return 1.0 / self.texel(radius)
