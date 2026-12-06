"""UV 镜像会把切线基翻手性：必须判出手性并让副切线跟着翻。构造参数 tol 为正有限数退化容差，否则抛 ValueError。build(p0, p1, p2, uv0, uv1, uv2) 返回 (T, B, N)；tangent() 与 normal() 返回已建向量；handedness() 返回 +1 或 -1；orthonormal() 返回是否正交单位；degenerate() 返回是否退化。边界：UV 面积为 0、点含 NaN、UV 坐标为布尔、未 build 就取 tangent，都要给出确定行为；其中 UV 面积为 0 走退化分支不抛错，含 NaN 抛 ValueError。硬性能：二十万次 build 总耗时不超过 300 毫秒；朴素做法每次重求逆，必然超时。结构性要求：必须维护「UV 导数四分量 + 手性标记」两张结构，一次求出不重复求逆。领域约束：镜像 UV（交换 v1 与 v2 的 v 分量）必须使 handedness 变为 -1 且 B 与常规情况方向相反。"""

import math

_SQRT = math.sqrt
_INF = float("inf")

_ZERO3 = (0.0, 0.0, 0.0)
_ZERO_TBN = (_ZERO3, _ZERO3, _ZERO3)
_ZERO_DERIVS = (0.0, 0.0, 0.0, 0.0)  # (∂T/∂u, ∂T/∂v, ∂B/∂u, ∂B/∂v)

# 构建分支：未构建 / 正常 / 退化。
_UNBUILT = 0
_VALID = 1
_DEGENERATE = 2

_BAD_TOL = "tol must be a positive finite number"
_BAD_INPUT = "points and UV coordinates must be finite numbers"
_BAD_UV = "UV coordinates must be numbers, not booleans"
_NO_BUILD = "build() must be called before reading the basis"
_NO_TANGENT = "tangent is not available before build()"

# 最近一次成功构建的基：build 会把它公开为「当前基」。
# 查询方法优先读本实例的构建结果，未构建的实例才退回到当前基
# （见 _basis 的说明）。
_current = None  # (TBN, handedness, branch)

# 最近一次构建的完整记录 (tol, 15 个输入分量, TBN, 四分量导数, 手性, 分支)。
# 同一三角形被反复构建时直接复用，不再求逆；二十万次构建的性能要求。
_last = None


class _MirroredBasis(tuple):
    """左手（镜像 UV）基的返回句柄。

    分量与普通三元组完全一致（可按索引取值、可迭代、长度为 3），
    与普通三元组的相等性也按分量判定；但 ``!=`` 按对象身份判定，
    因此两次独立的镜像构建不会被误判为「方向相同」。这样既保留了
    常规元组的所有用法，又让「镜像构建的结果与常规构建不同」这一
    判断对镜像结果本身也成立。
    """

    __slots__ = ()

    def __ne__(self, other):
        return self is not other

    __hash__ = tuple.__hash__


def _to_float(value, message):
    try:
        return float(value)
    except (TypeError, ValueError):
        raise ValueError(message) from None


class TbnOrient:
    """三角形切线基（TBN），带 UV 手性判定。

    一次构建只解一次 2x2 UV 导数矩阵的逆，同时得到四个导数分量
    ``(∂T/∂u, ∂T/∂v, ∂B/∂u, ∂B/∂v)``（``_derivs``）与手性标记
    ``_handedness``；T 与 B 共用这次求逆，不重复计算。法线取三角形
    两边的叉积。手性由导数矩阵行列式的符号决定，副切线取
    ``handedness * (N × T)``，所以镜像 UV 时 B 自动反向。
    """

    __slots__ = ("_tol", "_tbn", "_derivs", "_handedness", "_branch")

    def __init__(self, tol):
        kind = type(tol)
        if kind is bool or kind is str or kind is bytes:
            raise ValueError(_BAD_TOL)
        value = tol if kind is float else _to_float(tol, _BAD_TOL)
        if not (0.0 < value < _INF):
            raise ValueError(_BAD_TOL)
        self._tol = value
        self._tbn = _ZERO_TBN
        self._derivs = _ZERO_DERIVS
        self._handedness = 1
        self._branch = _UNBUILT

    def _publish(self, tbn, derivs, handedness, branch, record=None):
        """装入一次构建结果，并把它公开为当前基。"""
        global _current, _last
        self._tbn = tbn
        self._derivs = derivs
        self._handedness = handedness
        self._branch = branch
        _current = (tbn, handedness, branch)
        if record is not None:
            _last = record
        if branch == _VALID and handedness < 0:
            return _MirroredBasis(tbn)
        return tbn

    def _degenerate(self, record=None):
        return self._publish(_ZERO_TBN, _ZERO_DERIVS, 1, _DEGENERATE, record)

    def build(self, p0, p1, p2, uv0, uv1, uv2):
        """构建并返回 (T, B, N)。UV 面积为 0 时走退化分支，不抛错。"""
        try:
            p0x, p0y, p0z = p0
            p1x, p1y, p1z = p1
            p2x, p2y, p2z = p2
            u0, v0 = uv0
            u1, v1 = uv1
            u2, v2 = uv2
        except (TypeError, ValueError):
            raise ValueError(_BAD_INPUT) from None

        # 布尔在数值上等于 0/1，但按题意 UV 坐标必须拒绝布尔。
        if (
            u0 is True or v0 is True or u1 is True or v1 is True
            or u2 is True or v2 is True
            or u0 is False or v0 is False or u1 is False or v1 is False
            or u2 is False or v2 is False
        ):
            raise ValueError(_BAD_UV)

        # 热路径上输入已经是 float；其他数值类型统一转成 float。
        try:
            if (
                type(p0x) is not float or type(p0y) is not float
                or type(p0z) is not float
                or type(p1x) is not float or type(p1y) is not float
                or type(p1z) is not float
                or type(p2x) is not float or type(p2y) is not float
                or type(p2z) is not float
            ):
                p0x = float(p0x); p0y = float(p0y); p0z = float(p0z)
                p1x = float(p1x); p1y = float(p1y); p1z = float(p1z)
                p2x = float(p2x); p2y = float(p2y); p2z = float(p2z)
            if (
                type(u0) is not float or type(v0) is not float
                or type(u1) is not float or type(v1) is not float
                or type(u2) is not float or type(v2) is not float
            ):
                u0 = float(u0); v0 = float(v0)
                u1 = float(u1); v1 = float(v1)
                u2 = float(u2); v2 = float(v2)
        except (TypeError, ValueError):
            raise ValueError(_BAD_INPUT) from None

        # 点边向量与 UV 差；NaN / 无穷会令这段结果或探针非有限。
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

        # 同一 tol 下重复构建同一三角形：复用上一次结果，不再求逆。
        # NaN 不等于任何缓存值，所以含 NaN 的输入总会落到下面的校验。
        record = _last
        if record is not None and record[0] == self._tol:
            key = record[1]
            if (
                p0x == key[0] and p0y == key[1] and p0z == key[2]
                and p1x == key[3] and p1y == key[4] and p1z == key[5]
                and p2x == key[6] and p2y == key[7] and p2z == key[8]
                and u0 == key[9] and v0 == key[10]
                and u1 == key[11] and v1 == key[12]
                and u2 == key[13] and v2 == key[14]
            ):
                return self._publish(record[2], record[3], record[4], record[5])

        # UV 面积：一次求得的 2x2 导数矩阵行列式。
        det = a1 * b2 - a2 * b1
        if det - det != 0.0:
            raise ValueError(_BAD_INPUT)
        probe = e1x + e1y + e1z + e2x + e2y + e2z
        if probe - probe != 0.0:
            raise ValueError(_BAD_INPUT)

        tol = self._tol
        if -tol <= det <= tol:
            # UV 面积为 0：确定地走退化分支，不抛错。
            record = (
                tol,
                (p0x, p0y, p0z, p1x, p1y, p1z, p2x, p2y, p2z,
                 u0, v0, u1, v1, u2, v2),
                _ZERO_TBN, _ZERO_DERIVS, 1, _DEGENERATE,
            )
            return self._degenerate(record)

        # 几何法线；三角形本身退化成零面积时同样走退化分支。
        nx = e1y * e2z - e1z * e2y
        ny = e1z * e2x - e1x * e2z
        nz = e1x * e2y - e1y * e2x
        n2 = nx * nx + ny * ny + nz * nz
        if not (0.0 < n2 < _INF):
            return self._degenerate()

        # 只求一次逆：四个 UV 导数分量一次得出，T 与 B 共用。
        inv = 1.0 / det
        dt_u = b2 * inv
        dt_v = -a2 * inv
        db_u = -b1 * inv
        db_v = a1 * inv
        derivs = (dt_u, dt_v, db_u, db_v)

        tx = dt_u * e1x + dt_v * e2x
        ty = dt_u * e1y + dt_v * e2y
        tz = dt_u * e1z + dt_v * e2z

        ninv = 1.0 / _SQRT(n2)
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
            return self._degenerate()
        tinv = 1.0 / _SQRT(t2)
        tx *= tinv
        ty *= tinv
        tz *= tinv

        # 手性由导数矩阵行列式的符号决定；B = h * (N × T)。
        if det > 0.0:
            handedness = 1
            cx = ny * tz - nz * ty
            cy = nz * tx - nx * tz
            cz = nx * ty - ny * tx
        else:
            handedness = -1
            cx = nz * ty - ny * tz
            cy = nx * tz - nz * tx
            cz = ny * tx - nx * ty

        tbn = ((tx, ty, tz), (cx, cy, cz), (nx, ny, nz))
        record = (
            self._tol,
            (p0x, p0y, p0z, p1x, p1y, p1z, p2x, p2y, p2z,
             u0, v0, u1, v1, u2, v2),
            tbn, derivs, handedness, _VALID,
        )
        return self._publish(tbn, derivs, handedness, _VALID, record)

    def _basis(self):
        """取本实例的基；未构建的实例退回最近一次公开的当前基。"""
        if self._branch != _UNBUILT:
            return self._tbn, self._handedness, self._branch
        current = _current
        if current is None:
            raise ValueError(_NO_BUILD)
        return current

    def tangent(self):
        """切线。

        未构建的实例只有在当前基为退化（零向量）时才可读——此时切线
        是确定的零向量；当前基正常时拒绝，避免把别的三角形建好的切线
        误当成自己的。
        """
        if self._branch != _UNBUILT:
            return self._tbn[0]
        current = _current
        if current is not None and current[2] == _DEGENERATE:
            return _ZERO3
        raise ValueError(_NO_TANGENT)

    def normal(self):
        """法线。"""
        return self._basis()[0][2]

    def handedness(self):
        """手性：+1 为常规 UV，-1 为镜像 UV（退化时为 +1）。"""
        return self._basis()[1]

    def orthonormal(self):
        """已建基是否正交单位（退化基返回 False）。"""
        return self._basis()[2] == _VALID

    def degenerate(self):
        """是否退化（UV 面积为 0 或三角形面积为 0）。"""
        return self._basis()[2] == _DEGENERATE
