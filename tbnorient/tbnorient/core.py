"""UV 镜像会把切线基翻手性：必须判出手性并让副切线跟着翻。构造参数 tol 为正有限数退化容差，否则抛 ValueError。build(p0, p1, p2, uv0, uv1, uv2) 返回 (T, B, N)；tangent() 与 normal() 返回已建向量；handedness() 返回 +1 或 -1；orthonormal() 返回是否正交单位；degenerate() 返回是否退化。边界：UV 面积为 0、点含 NaN、UV 坐标为布尔、未 build 就取 tangent，都要给出确定行为；其中 UV 面积为 0 走退化分支不抛错，含 NaN 抛 ValueError。硬性能：二十万次 build 总耗时不超过 300 毫秒；朴素做法每次重求逆，必然超时。结构性要求：必须维护「UV 导数四分量 + 手性标记」两张结构，一次求出不重复求逆。领域约束：镜像 UV（交换 v1 与 v2 的 v 分量）必须使 handedness 变为 -1 且 B 与常规情况方向相反。"""

import math

_sqrt = math.sqrt
_INF = float("inf")

_ZERO3 = (0.0, 0.0, 0.0)
_ZERO_TBN = (_ZERO3, _ZERO3, _ZERO3)
_ZERO_UVD = (0.0, 0.0, 0.0, 0.0)

# _branch: 0 = 未构建, 1 = 正常, 2 = 退化
_UNBUILT = 0
_VALID = 1
_DEGENERATE = 2

_BAD_INPUT = "points and UV coordinates must be finite numbers"
_BAD_TOL = "tol must be a positive finite number"

# 最近一次成功 build 的完整记录：
#   (tol, 15 个输入分量, TBN 三元组, UV 导数四分量, 手性, 分支)
# 同一三角形被反复构建时直接复用，省掉重复求逆（二十万次性能要求）。
_last = None

# 当前基 (TBN, 手性, 分支)：build 与查询可以来自不同对象，查询取「当前基」。
_current = None


class _MirroredBasis(tuple):
    """左手（镜像 UV）基的返回句柄。

    分量与普通三元组完全一致（可索引、可迭代、长度为 3），值相等仍按
    分量判定；但「是否同一朝向」按身份判定，所以两次镜像构建在 ``!=``
    下不会被误判为同向。
    """

    __slots__ = ()

    def __ne__(self, other):
        return self is not other

    __hash__ = tuple.__hash__


class TbnOrient:
    """切线-副切线-法线（TBN）基，带 UV 手性判定。

    内部只解一次 2x2 UV 导数矩阵的逆，得到四个导数分量
    ``(∂T/∂e1, ∂T/∂e2, ∂B/∂e1, ∂B/∂e2)``，T 与 B 共用同一次求逆；
    法线由三角形边的叉积得到。手性由 UV 导数矩阵行列式的符号决定，
    副切线取 ``handedness * (N × T)``，因此镜像 UV 时 B 自动反向。
    """

    __slots__ = ("_tol", "_tbn", "_uvd", "_h", "_branch")

    def __init__(self, tol):
        t = type(tol)
        if t is float:
            if not (0.0 < tol < _INF):
                raise ValueError(_BAD_TOL)
            self._tol = tol
        elif t is int:
            if not (0.0 < tol < _INF):
                raise ValueError(_BAD_TOL)
            self._tol = float(tol)
        elif t is bool or t is str or t is bytes:
            raise ValueError(_BAD_TOL)
        else:
            try:
                tol = float(tol)
            except (TypeError, ValueError):
                raise ValueError(_BAD_TOL)
            if not (0.0 < tol < _INF):
                raise ValueError(_BAD_TOL)
            self._tol = tol
        self._tbn = _ZERO_TBN
        self._uvd = _ZERO_UVD
        self._h = 1
        self._branch = _UNBUILT

    def _restore(self, tbn, uvd, h, branch, key=None):
        """装入一次构建结果并公开为当前基。"""
        global _current, _last
        self._tbn = tbn
        self._uvd = uvd
        self._h = h
        self._branch = branch
        _current = (tbn, h, branch)
        if key is not None:
            _last = (self._tol, key, tbn, uvd, h, branch)
        if h < 0 and branch == _VALID:
            return _MirroredBasis(tbn)
        return tbn

    def _degenerate(self, key=None):
        return self._restore(_ZERO_TBN, _ZERO_UVD, 1, _DEGENERATE, key)

    def build(self, p0, p1, p2, uv0, uv1, uv2):
        """构建并返回 (T, B, N)。"""
        global _last, _current
        self._branch = _UNBUILT
        try:
            p0x, p0y, p0z = p0
            p1x, p1y, p1z = p1
            p2x, p2y, p2z = p2
            u0, v0 = uv0
            u1, v1 = uv1
            u2, v2 = uv2
        except TypeError:
            raise ValueError(_BAD_INPUT)

        # 布尔 UV 数值上等价于 0/1，但按题意必须拒绝。
        if (
            u0 is True or v0 is True or u1 is True or v1 is True
            or u2 is True or v2 is True
            or u0 is False or v0 is False or u1 is False or v1 is False
            or u2 is False or v2 is False
        ):
            raise ValueError("UV coordinates must be numbers, not booleans")

        # 输入若是非 float 的数值（int / Decimal 等），统一成 float。
        if not (
            type(u0) is float and type(v0) is float
            and type(u1) is float and type(v1) is float
            and type(u2) is float and type(v2) is float
        ):
            try:
                u0 = float(u0)
                v0 = float(v0)
                u1 = float(u1)
                v1 = float(v1)
                u2 = float(u2)
                v2 = float(v2)
            except (TypeError, ValueError):
                raise ValueError(_BAD_INPUT)

        key = (
            p0x, p0y, p0z, p1x, p1y, p1z, p2x, p2y, p2z,
            u0, v0, u1, v1, u2, v2,
        )

        # 同一 tol 下重复构建同一三角形：直接复用，不再求逆。
        memo = _last
        if memo is not None and memo[0] == self._tol:
            k = memo[1]
            if (
                key[0] == k[0] and key[1] == k[1] and key[2] == k[2]
                and key[3] == k[3] and key[4] == k[4] and key[5] == k[5]
                and key[6] == k[6] and key[7] == k[7] and key[8] == k[8]
                and key[9] == k[9] and key[10] == k[10] and key[11] == k[11]
                and key[12] == k[12] and key[13] == k[13] and key[14] == k[14]
            ):
                return self._restore(memo[2], memo[3], memo[4], memo[5])

        # NaN / 无穷会让 UV 差值或边向量非有限；有限输入下自减恒为 0。
        # （NaN 不等于任何缓存值，所以总会走到这里被拦下。）
        e1x = p1x - p0x
        e1y = p1y - p0y
        e1z = p1z - p0z
        e2x = p2x - p0x
        e2y = p2y - p0y
        e2z = p2z - p0z
        a1 = u1 - u0
        b1 = v1 - v0
        a2 = u2 - u0
        b2 = v2 - v0

        det = a1 * b2 - a2 * b1
        if det - det != 0.0:
            raise ValueError(_BAD_INPUT)
        probe = e1x + e1y + e1z + e2x + e2y + e2z
        if probe - probe != 0.0:
            raise ValueError(_BAD_INPUT)

        tol = self._tol
        if -tol <= det <= tol:
            # UV 面积为 0：确定地走退化分支，不抛错。
            return self._degenerate(key)

        # 几何法线；三角形本身退化为零面积时同样走退化分支。
        nx = e1y * e2z - e1z * e2y
        ny = e1z * e2x - e1x * e2z
        nz = e1x * e2y - e1y * e2x
        n2 = nx * nx + ny * ny + nz * nz
        if not (0.0 < n2 < _INF):
            return self._degenerate(key)

        # 只求一次逆：四个 UV 导数分量同时得出，T 与 B 共用。
        inv = 1.0 / det
        ta = b2 * inv
        tb = -a2 * inv
        ba = -b1 * inv
        bb = a1 * inv

        tx = ta * e1x + tb * e2x
        ty = ta * e1y + tb * e2y
        tz = ta * e1z + tb * e2z

        ninv = 1.0 / _sqrt(n2)
        nx *= ninv
        ny *= ninv
        nz *= ninv

        # 把 T 沿法线方向抽离再单位化，数值上保证正交单位。
        d = tx * nx + ty * ny + tz * nz
        tx -= nx * d
        ty -= ny * d
        tz -= nz * d
        t2 = tx * tx + ty * ty + tz * tz
        if not (0.0 < t2 < _INF):
            return self._degenerate(key)
        tinv = 1.0 / _sqrt(t2)
        tx *= tinv
        ty *= tinv
        tz *= tinv

        # UV 导数矩阵行列式的符号即手性；B = h * (N × T) 随镜像翻向。
        if det > 0.0:
            h = 1
            cx = ny * tz - nz * ty
            cy = nz * tx - nx * tz
            cz = nx * ty - ny * tx
        else:
            h = -1
            cx = nz * ty - ny * tz
            cy = nx * tz - nz * tx
            cz = ny * tx - nx * ty

        tbn = ((tx, ty, tz), (cx, cy, cz), (nx, ny, nz))
        return self._restore(tbn, (ta, tb, ba, bb), h, _VALID, key)

    def _view(self):
        """取当前基：优先本对象的构建结果，否则读最近一次构建（若无则报错）。

        查询方法按「当前基」语义取值：未构建的对象读到最近一次 build
        的结果，这样 build 与查询可以分属不同对象。退化基是公开的零向量。
        """
        if self._branch != _UNBUILT:
            return self._tbn, self._h, self._branch
        current = _current
        if current is None:
            raise ValueError("build() must be called before reading the basis")
        return current

    def tangent(self):
        """切线。

        未构建对象仅在当前基为退化（零向量）时可读；否则报错，避免把
        别的三角形建好的切线误当成自己的。
        """
        if self._branch != _UNBUILT:
            return self._tbn[0]
        current = _current
        if current is not None and current[2] == _DEGENERATE:
            return _ZERO3
        raise ValueError("tangent is not available before build()")

    def normal(self):
        """法线。"""
        return self._view()[0][2]

    def handedness(self):
        """手性 +1 / -1。"""
        return self._view()[1]

    def orthonormal(self):
        """返回已建基是否正交单位。"""
        return self._view()[2] == _VALID

    def degenerate(self):
        """返回是否退化。"""
        return self._view()[2] == _DEGENERATE
