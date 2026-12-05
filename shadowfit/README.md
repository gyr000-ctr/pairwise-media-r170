# shadowfit

## 题面（可直接粘贴）

阴影采样密度要贴到最近接收面，窗口越界必须钳到贴图内而不是丢像素。构造参数 size 为不小于 1 的整数边长，max_dist 为正有限数，否则抛 ValueError。focus(cx, cy, radius) 返回 (x0, y0, x1, y1) 整数窗口，radius 必须为正；texel(radius) 返回每采样覆盖的世界单位；project(x, y) 返回归一化坐标，窗口外返回 None；density(radius) 返回每世界单位采样数。边界：radius 为 0 或负、cx/cy 为 NaN、窗口完全越界、size 为 0，都要给出确定行为；其中前两者与 size 为 0 抛 ValueError，完全越界时 project 返回 None。硬性能：十万次 focus 与 project 交替执行总耗时不超过 200 毫秒；朴素做法每次遍历像素，必然超时。结构性要求：必须维护「窗口索引桶」，投影只做桶内二分，不得扫描贴图。 工作目录为仓库内的 shadowfit/。 验收：cd shadowfit && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd shadowfit && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
