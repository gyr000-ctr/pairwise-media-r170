# fresnelsplit

## 题面（可直接粘贴）

两层介质的菲涅尔必须满足能量守恒：反射与折射不能各自独立算。构造参数 n1 与 n2 为正有限数且不相等，否则抛 ValueError。reflect(cos) 返回反射率，cos 落在 (0,1]；transmit(cos) 返回折射率；split(cos) 返回 (反射, 折射) 且和必须为 1；total_internal(cos) 返回全反射判定。边界：cos 越界或为 0、cos 为 NaN、n1 等于 n2、未 solve 就调 split，都要给出确定行为；其中前三类抛 ValueError，cos 为 0 抛 ValueError。硬性能：二十万次 split 调用总耗时不超过 200 毫秒；朴素做法每次重算两个角度的三角函数，必然超时。结构性要求：必须维护「cos→(反射, 折射)」查表，求值只做一次插值。领域约束：任意 cos 下 reflect+transmit 必须严格等于 1，全反射时 transmit 为 0 且 reflect 为 1。 工作目录为仓库内的 fresnelsplit/。 验收：cd fresnelsplit && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd fresnelsplit && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
