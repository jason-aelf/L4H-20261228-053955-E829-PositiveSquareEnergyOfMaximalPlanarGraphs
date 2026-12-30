# E829 的 15 阶和 16 阶整数证书

极大平面图的正平方能量在 15 阶和 16 阶严格大于三倍顶点数。这里给出可重放的有限计算，依赖 plantri 的枚举完备性及下文的迹不等式。题仓的全称命题仍开放。

冻结命题中的平面图采用边内点互不相交的平面绘制。对这里的阶数，边极大平面简单图有三连通球面三角剖分嵌入。plantri 5.5 默认生成所有三连通球面三角剖分，每个嵌入同构类保留一个代表，计数包含镜像等价。正平方能量在顶点重标号下不变，因此按图同构类核验即可。参见 [plantri 5.5 手册](https://users.cecs.anu.edu.au/~bdm/plantri/plantri-guide.txt) 的 “Selecting the graph class” 和 “Counts of graphs”。

令 (A) 为邻接矩阵，(A_+) 和 (A_-) 为其半正定的正、负谱部分，满足 (A=A_+-A_-) 和 (mathrm{tr}(A_+^2)=s^+(G))。对任意半正定矩阵 (K)，

```math
s^+(G)-igl(2\operatorname{tr}(AK)-\operatorname{tr}(K^2)igr)
=\|A_+-K\|_F^2+2\operatorname{tr}(A_-K)\ge0.
```

第二项非负，因为 (\operatorname{tr}(A_-K)=\operatorname{tr}(A_-^{1/2}KA_-^{1/2}))。Floats 仅用来选择整数矩阵 (W)。令 (M=WW^	op) 和 (K=M/256^2)，用有溢出上界保护的整数运算核验下式左侧严格为正。

```math
2\cdot256^2\operatorname{tr}(AM)-\operatorname{tr}(M^2)-3n\cdot256^4>0.
```

| 阶数 | 枚举数 | 最大度至少 14 的图数 | 最小证书余量的分子 | 对应 graph6 |
| --- | ---: | ---: | ---: | --- |
| 10 | 233 | 0 | 1,054,885,624 | `I\|eKKF@^w` |
| 11 | 1,249 | 0 | 2,806,240,313 | `J\|eKKE@oJ~_` |
| 12 | 7,595 | 0 | 5,001,639,704 | `K\|eKKE@_M?n~` |
| 13 | 49,566 | 0 | 7,013,249,784 | `L\|eKKE@_K?w@^~` |
| 14 | 339,722 | 0 | 8,587,651,008 | `M\|eKKE@_K?o@o@^~_` |
| 15 | 2,406,841 | 7,528 | 10,140,123,310 | `N\|eKKE@_K?o@_@o?n~w` |
| 16 | 17,490,241 | 184,322 | 11,896,176,076 | `O\|eKKE@_K?o@_@_?w?J~~` |

余量的分母均为 (256^4=4,294,967,296)。它们是下界证书的余量，真实能量可能更大。枚举数与手册中的 “all” 列逐项一致。

使用 plantri 5.5、Python 3.9.6 和 NumPy 2.0.2 重放。先从 [plantri 项目页](https://users.cecs.anu.edu.au/~bdm/plantri/) 获取 5.5 源码并编译。

```sh
python3 -m pip install numpy==2.0.2
python3 verify_planar_energy.py /path/to/plantri 10 11 12 13 14 15 16
```

不同线性代数库可能生成不同的整数证书。每个证书都须通过整数式，才能计为核验成功。

Correia 的 Theorem 2 已覆盖 10 至 14 阶。题仓讨论另给出最大度至 13 的范围。这里采用相同的半正定迹方法，新增逐图生成、核验整数证书的独立计算，覆盖了 15 和 16 阶的所有度数。没有使用其他贡献者的代码。来源与背景见 [Akbari 等人，Conjecture 9.5(i)](https://arxiv.org/pdf/2506.07264v1#page=22)、[Correia v2.0，Theorem 2 和 §3](https://zenodo.org/records/25261422/files/planar-sq-energy-brandt.pdf)、[题仓的 Gram 证书讨论](https://github.com/lean4human/L4H-20261228-053955-E829-PositiveSquareEnergyOfMaximalPlanarGraphs/issues/2#issuecomment-8147943119) 和[最大度 13 的讨论](https://github.com/lean4human/L4H-20261228-053955-E829-PositiveSquareEnergyOfMaximalPlanarGraphs/issues/2#issuecomment-8203343314)。

原创说明按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 提供。重放脚本采用题仓的软件许可。

## 17 阶、最大度至少 14

输出过滤器仅跳过最大度较小的已生成图，不改变 plantri 的生成搜索树。用同一过滤器重放 15、16 阶，与未过滤计算记录的最大度至少 14 的图数分别一致。17 阶的全部 2,892,452 个过滤输出通过整数证书，最小分子为 13,560,599,188，对应 graph6 为 `P|eKKE@_K?o@_@_?o?M?@^~{`。本次验证覆盖 17 阶的高最大度图。低最大度范围见上文引用的题仓论证。

```sh
# Copy minimum_max_degree_14.c next to the plantri 5.5 source first.
cc -O3 '-DPLUGIN="minimum_max_degree_14.c"' plantri.c -o plantri_minmax14
python3 verify_planar_energy.py /path/to/plantri_minmax14 15 16 17
elan run leanprover/lean4:v4.35.0 lean PlanarEnergy17.lean
```

Lean 文件独立核验上述最小余量代表的矩阵迹及严格正余量。枚举的完备性和谱不等式的论证见上文。

## 18 阶、最大度至少 14

使用同一个 plantri 5.5 输出过滤器，18 阶的全部 37,044,222 个过滤输出通过整数证书。最小余量为 14,981,212,928 / 4,294,967,296，对应图的 graph6 为 `Q|eKKE@_K?o@_@_?o?K?@o?D~~w`。Lean 独立重算该图的两项整数迹及余量，定理无公理。低最大度范围沿用上文题仓中的论证。

```sh
python3 verify_planar_energy.py /path/to/plantri_minmax14 18
elan run leanprover/lean4:v4.35.0 lean --trust=0 -DwarningAsError=true PlanarEnergy18.lean
```

[枚举日志](order18.log)
