# fogscatter

## 题面（可直接粘贴）

体积雾不只有透射衰减，还有内散射；两者必须分开积分，混在一起会偏色。构造参数 density 与 falloff 为正有限数，bands 为不小于 1 的整数，否则抛 ValueError。transmittance(d) 返回透射率，d 非负；scatter(d) 返回累计内散射；total(d) 返回透射加散射且必须为 1；bands() 返回分段数。边界：d 为负、d 为 NaN、density 为 0、bands 为 0，都要给出确定行为；全部抛 ValueError。硬性能：二十万次 total 调用总耗时不超过 200 毫秒；朴素做法逐段累乘累加，必然超时。结构性要求：必须维护「透射率分段表 + 散射分段表」两张表，求值各一次乘加。领域约束：任意距离下 transmittance(d)+scatter(d) 必须严格等于 1。 工作目录为仓库内的 fogscatter/。 验收：cd fogscatter && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd fogscatter && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：图形渲染
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
