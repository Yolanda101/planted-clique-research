# 低于平方根尺度的种植团检测

给定一个有 $n$ 个顶点的无向简单图。零假设下各边独立，以概率 $1/2$ 出现。在备择假设下，先生成同样的随机图，再从所有大小为 $k$ 的顶点子集中均匀选一个，将其内部补成完全图。对于任意固定 $0<\varepsilon<1/2$，取 $k=\lfloor n^{1/2-\varepsilon}\rfloor$。猜想断言，没有随机多项式时间检验能使两类错误概率同时趋于零。

**原猜想仍开放。** 本目录给出一个受限问题的证明，确定低次数似然比二阶矩转变的临界常数。记 $L=\log_2 n$，把似然比正交投影到边变量中总次数至多 $D=\lfloor cL^2\rfloor$ 的多项式空间。当 $c\le c_\ast$ 时，投影的二阶矩趋于 1；当 $c>c_\ast$ 时，它至少以 $2^{\Omega(L^2)}$ 的速度增长。这里

$$
c_\ast=\frac{8\varepsilon^2}{\max_{0<p\le1/2} h_2(p)^2/p}\approx3.03750914\,\varepsilon^2.
$$

在首项取临界值时，笔记还给出了次数阈值的两项修正。令 $p_*\approx0.24148514$ 为 $h_2(p)/\sqrt p$ 的最大点，$\gamma=\sqrt{2c_*/p_*}$，并定义

$$
 b_* = \frac{c_*}{\varepsilon},\qquad
 d_* = \frac{c_*}{\varepsilon}\left(\log_2\gamma-\log_2e+\frac{\varepsilon}{\gamma}\right).
$$

| 次数 $D$ 的展开 | 投影二阶矩趋于 1 | 投影二阶矩减 1 的增长下界 |
| --- | --- | --- |
| $c_*L^2+bL\log_2L+o(L\log L)$ | $b<b_*$ | $b>b_*$ 时至少为 $2^{\Omega(L\log L)}$ |
| $c_*L^2+b_*L\log_2L+dL+o(L)$ | $d<d_*$ | $d>d_*$ 时至少为 $2^{\Omega(L)}$ |

在 $d=d_*$ 处，线性阶的判据消失，更细的临界情形仍待确定。

二阶矩趋于 1 时，这一类多项式统计量的均值偏移相对于零假设标准差趋于零。二阶矩发散仅说明这种均值偏移可以增大。把这个结论提升到一般随机多项式时间算法，仍缺少证明。

[英文研究笔记（PDF）](Planted-Clique.pdf) · [LaTeX 源码](Planted-Clique.tex) · [精确枚举](verify.py) · [完整研究包](Planted-Clique-Research.zip)

## 复算

从本目录运行以下命令。脚本仅依赖 Python 标准库，逐图检验似然比、各个傅里叶系数，以及按顶点支持和按两个种植团交集计算的全部截断二阶矩。

```sh
python3 -I -S verify.py
```

例如 $n=6,k=4$ 时，次数上限分别取 0、1、2 和全部边，所得二阶矩依次为 $1,17/5,6,28/3$。

## 文献

- Cheng Mao 的假设检验讲义第 6.4.2 节推导了固定团大小模型的低次数似然比。[Hypothesis Testing](https://cmao35.math.gatech.edu/pdf/testing.pdf)
- Kunisky 与 Mao 研究了团大小是 $\sqrt n$ 的固定倍数时，多项式算法的运行时间与可检测常数。[arXiv:2609.24780](https://arxiv.org/abs/2609.24780)
