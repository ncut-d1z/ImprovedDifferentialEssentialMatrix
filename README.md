# ImprovedDifferentialEssentialMatrix

研究 Ma、Košecká 和 Sastry（2000）的两种线速度方向估计，给出其精度差异的局部解释，并以两者的**有符号误差交叉二阶矩**改进最终平移方向。项目保留 Ma 的角速度求解、候选选择和定号规则。评估对象是有向平移的角误差，不恢复平移速率。

**[IEEE 双栏论文 PDF（7 页）](paper/main.pdf)** · [LaTeX 源文件](paper/main.tex) · [参考文献](paper/references.bib) · [论文预览](paper/overview.jpg) · [复现子模块](https://github.com/ncut-d1z/DifferentialEssentialMatrix/tree/4e8707a8d1b48c2c25ebd2c1cc6be1bee249feb6)

## 固定 1 px 的新实验

这里比较两个增益。**解析法**从每帧光流的联合雅可比与噪声协方差计算 K，无需加载标定表。**查表法**使用已有的 60 万次模拟标定结果，两者在推理时均不需要真值。两者只修正平移方向，角速度与 Ma 原算法相同。

![1 px 下的方向偏差、逐次误差和联合协方差检验](results/propagation/propagation.png)

图 (a)、(b) 沿用 Ma 图 3、4 的 +Y 平移、+X 旋转，旋转固定 1°/帧。横轴是主点处深度为 250 时的平移和旋转像速比 R，从 0.25 到 10，步长 0.25。每档合并 20 组各 500 次中的有效估计。图 (a) 先对方向向量算术平均，再求偏差角。图 (b) 先逐次求角误差，再算术平均。**解析法在 40 档中有 39 档降低了逐次平均角误差，有 14 档降低了均值方向偏差**，均相对 $v_0$。两个判断不能互换。

下表列出平均角误差（°）。最后一列是同次 $v_0$ 误差减去解析法误差的均值及逐档 95% 区间，未作多重比较校正。

| R | 有效数 | $v_0$ | $v^*$ | 原查表法 | 解析法置 $C=0$ | 解析法 | 改善及区间 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.25 | 8,943 | 88.397 | 85.255 | 89.422 | 87.423 | 88.491 | −0.095 [−0.200, 0.010] |
| 1 | 9,945 | 22.702 | 16.571 | 14.017 | 12.098 | 11.435 | 11.267 [10.967, 11.566] |
| 1.25 | 9,986 | 11.319 | 12.204 | 5.953 | 5.800 | 5.156 | 6.164 [5.988, 6.339] |
| 2.5 | 10,000 | 3.056 | 11.139 | 1.766 | 1.952 | 1.474 | 1.582 [1.540, 1.624] |
| 5 | 10,000 | 1.388 | 11.632 | 1.135 | 1.161 | 0.709 | 0.679 [0.661, 0.697] |
| 10 | 10,000 | 0.679 | 11.980 | 0.904 | 0.628 | 0.352 | 0.327 [0.318, 0.335] |

在 R 从 1 增到 5 时，合并后的旋转方向偏差从 0.111° 降到 0.032°，逐次旋转角误差均值从 16.754° 降到 9.271°。完整曲线见[复现仓库的首组和重复区间](https://github.com/ncut-d1z/DifferentialEssentialMatrix/blob/4e8707a8d1b48c2c25ebd2c1cc6be1bee249feb6/results/ratios/ratios.png)及[合并数据](https://github.com/ncut-d1z/DifferentialEssentialMatrix/blob/4e8707a8d1b48c2c25ebd2c1cc6be1bee249feb6/results/ratios/pooled.csv)。比值 0.25 时有 10.57% 的尝试无法定号。小平移下不可只凭有效样本的均值方向判断稳定性。

图 (c) 在 R = 5 时沿 +X 平移，改变旋转轴。5° 至 180° 的 36 档共 144,000 个配对，逐次平均角误差分别为 $v_0$ 1.4065°、原查表法 1.1812°、解析法 0.8812°、解析法忽略交叉项 1.7013°。图中另有 0° 对照。该图复用子模块的随机样本。同一组场景在不同夹角下重复使用。独立抽取的三维随机轴在 R = 1 时，解析法 17.892°，优于 $v_0$ 的 18.959°，仍落后查表法的 17.437°。R = 2.5 和 5 时，解析法分别为 2.829° 和 1.176°，均优于另两者。

图 (d) 将固定点云上无噪声解处预测的联合协方差与每档 20,000 次扰动的样本协方差比较。R = 5、0.1 px 时相对误差 0.53%，到 1 px 已达 28.8%。R = 1、1 px 时达 97.9%。对 15 个场做中心差分，解析雅可比最大相对误差为 $3.80\times10^{-8}$。导数正确也不能保证在大噪声或候选切换时协方差近似仍然准确。

**图 8 的阴影。** 参考图保留首组 200 次的等权向量平均。阴影基于 20 个分组统计量，单独一组可以落在区间外。15°、2 px 时全部 200 个 $v^*$ 权重均为 0.005。删除其中任意一个样本，偏差仍高于原组间 P95。详见[逐点复核](https://github.com/ncut-d1z/DifferentialEssentialMatrix/blob/4e8707a8d1b48c2c25ebd2c1cc6be1bee249feb6/results/angles/example_summary.csv)。本仓库的几何图和增益图使用合并数据，未改变原始平均口径。

[解析推导](DERIVATION.md) · [实现](propagation.py) · [速度比](results/propagation/ratio.csv) · [夹角](results/propagation/angle.csv) · [独立随机轴](results/propagation/isotropic.csv) · [协方差](results/propagation/validation.csv) · [差分](results/propagation/derivatives.csv)

## 原查表方法的多噪声实验

在中心像速比 5、沿 +X 平移、旋转轴从 +X 经 +Y 转向 −X 的 36 角 × 20 档非零噪声独立测试中，**平均误差从 1.536° 降至 1.330°，相对降低 13.4%**。每格新抽 400 次，共 288,000 次。配对误差减少量的 95% 区间为 [0.2051°, 0.2077°]。714 格的平均误差、712 格的灵敏度、507 格的样本偏差有所改善。

![各夹角的平均误差与逐格收益](results/gain.png)

六个平均误差变差的单元全在 180°，噪声为 0.1、0.2、0.4、0.5、0.9 和 1.2 px/帧。下表均为角度（°）。无交叉项与有交叉项的矩阵方法使用相同的正则化及限幅规则。

| 测试场景 | 有效配对 | $v_0$ | $v^*$ | 球面中点 | 忽略交叉项 | 标量增益 | 矩阵增益 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 图 8 同轴，0° | 20,000 | 1.529 | 17.010 | 8.670 | 1.578 | 1.526 | **1.518** |
| 5°–180° 扫描 | 288,000 | 1.536 | 16.495 | 8.783 | 1.736 | 1.407 | **1.330** |
| 沿 +Y 平移，绕 +X，比例 1 | 9,979 | 16.537 | 11.859 | 11.038 | 9.566 | 11.343 | **9.409** |
| 沿 +Y 平移，绕 −X，比例 1 | 9,963 | 16.129 | 29.152 | 22.439 | 19.228 | 11.731 | **9.961** |
| 随机三维轴，比例 1 | 39,638 | 23.490 | 28.048 | 24.900 | 24.199 | 23.002 | **22.675** |
| 随机三维轴，比例 2.5 | 39,998 | **4.332** | 14.658 | 8.410 | 5.275 | 4.448 | 4.386 |
| 随机三维轴，比例 5 | 40,000 | **1.525** | 13.031 | 6.683 | 1.640 | 1.539 | 1.528 |

**适用范围。** 在各向同性随机三维轴上，比例 2.5、3.75 和 6 的平均误差高于 $v_0$，比例 5 的差值区间跨过零。图 8 原同轴条件下收益也很小。配对区间以已标定的表为条件，未对多重比较进行调整。全部结果来自合成连续光流，尚无真实图像验证。

## 两种估计为什么不同

![参考数据中的角误差与相关性](results/geometry.png)

1. 设计矩阵记作 $[B\ D]$，其中 $D$ 由像面二次项组成。改变旋转，在固定点云、平移和同一份加性噪声下，只会给 $B$ 加上 $DH$。投影 $P_D=I-DD^\dagger$ 可将其消去。若干净矩阵秩为 8，零奇异方向分离且定号稳定，则 $v_0$ 的一阶扰动与旋转无关。Ma 对完整九维向量作单位约束，高阶项仍会变化。
2. 特殊对称部分的候选沿极端特征向量的系数含平方根。平行或反平行时，其中一个系数从零起步，一阶正扰动可以引出平方根量级的方向偏移。这个局部解释没有给出任意噪声下的固定排序。
3. 在参考扫描的 90°、1 px 处，角误差大小的 Pearson 相关系数为 0.580，Y、Z 分量相关系数分别为 0.227 和 0.861。仅凭第一个数无法决定该往哪个方向修正。

## 融合方法

在 $x=v_0$ 处选取切平面基，令 $\delta=\log_x(v^*)$、$t=\log_x(d)$，其中真方向 $d$ 只用于离线标定和评估。记 $e_0=-t$，$e_*= \delta-t$。在每个观测条件分组内估计

$$
A=E[e_0e_0^T],\quad B=E[e_*e_*^T],\quad C=E[e_0e_*^T].
$$

最小化 $E[\|e_0+K\delta\|^2]$ 得出总体解及更新

$$
K=(A-C)(A+B-C-C^T)^\dagger,\qquad \hat d=\exp_x(K\delta).
$$

### 直接从光流协方差求增益

令 $J_0,J_*$ 为两种估计在同一切平面内对 $2N$ 个像素光流分量的雅可比。固定观测点，在线性误差均值为零的近似下

$$
A\simeq J_0\Sigma J_0^T,\quad B\simeq J_*\Sigma J_*^T,\quad C\simeq J_0\Sigma J_*^T.
$$

将上式代入 K，只需光流噪声协方差的相对结构。独立同方差时可直接设 $\Sigma=I$。为了得到有量纲的预测协方差，仍需输入实际方差。解析分支提供局部中心协方差，原查表法估计分组内含偏差的二阶矩。两者的统计条件不同。[详细推导](DERIVATION.md)包含正规方程、奇异情形、SVD、归一化、特殊对称投影、候选分解与球面对数的导数。

### 查表估计二阶矩

原查表实现保留偏差对二阶矩的贡献。增益可以为负。测试集 90°、1 px 处第二个切向分量相关系数为 0.816，平均增益矩阵第二个对角元为 −0.0504。在这个单元内，反向修正将平均误差从 1.404° 降至 1.037°。这些数字来自新的 400 次测试，与前述参考扫描的 4,000 次样本分开。

查表特征为去除二次项后的光流均方根、初始方向 Z 分量绝对值、平均光流模与均方根之比、候选夹角及估计轴对齐程度。每格少于 100 个有效标定样本时保留 $v_0$。其余格采用迹正则化，增益矩阵的奇异值上限为 1。672 格中 344 格达到样本门槛。标定和推理均采用 512 × 512、60° 视场角的像素标度。更换相机或帧率后应重新验证。

## 数据与复核

- [参考仓库](DifferentialEssentialMatrix) 为真正的 Git 子模块，锁定在 `4e8707a`。复用 Ma 求解器、相机模型、图 8 和新增夹角数据。[初版结果](development/tests.csv)保留了只在速度比 1 和 5 标定时，比例 2.5 上出现的退化。
- 原查表实验采用对数均匀的比例 0.8–6。60 万个标定场景中有 596,576 个有效配对。另抽 648,000 个测试场景，646,650 个有效，全部方法在同一批成功配对上比较。标定、随机测试、反例复核和夹角扫描使用独立随机流。未把真夹角、真速度、深度或噪声档输入估计器。
- [标定表](results/model.json) · [总体比较与置信区间](results/tests.csv) · [740 格结果](results/grid.csv) · [偏差、灵敏度、交叉协方差与增益](results/diagnostics.csv) · [按角度合并](results/angle.csv) · [测试计数](results/run.json)

### 获取与复验

```bash
git clone --recurse-submodules https://github.com/ncut-d1z/ImprovedDifferentialEssentialMatrix.git
cd ImprovedDifferentialEssentialMatrix
git submodule update --init --recursive
python -m pip install -r requirements.txt
python -m unittest -v test_fusion test_propagation
python audit.py
python figures.py
python propagation_study.py --workers 4 --out local-results/propagation
python plot_propagation.py --path local-results/propagation --figures local-results/figures
```

`python study.py --out local-results` 在单独目录复跑全部标定与测试。`python study.py` 会更新仓库内的 `results`，之后运行 `python audit.py` 和 `python figures.py` 可重建诊断表和插图。推荐 Python 3.12、NumPy 2.3.5 和 Matplotlib 3.10.8，运行前可将 `OPENBLAS_NUM_THREADS` 与 `OMP_NUM_THREADS` 设为 1。

### 解析法单次调用

已知 q、u 时直接调用下列接口。q、u 是相同形状的 N × 3 归一化透视点和光流，第三列分别为 1 和 0。协方差按像素光流的 x、y 顺序逐点交错排列。方形像素相机请传入实际像素焦距。

```python
from propagation import estimate
from experiments.model import FOCAL_PX

status, direction, info = estimate(q, u, covariance_px=1.0, focal_px=FOCAL_PX)
if status == "ok":
    A, B, C, K = (info[key] for key in ("A", "B", "C", "K"))
```

covariance_px 可取标量方差或完整的 2N × 2N 半正定矩阵。解析路径不加载 model.json。导数分支退化时返回 fallback_v0 和原方向，此时忽略诊断矩阵。Ma 本身失败时无方向输出。推理不需要场景深度、角速度真值或平移方向真值。

### 查表法单次调用

```python
import numpy as np
from fusion import estimate, load_model
from experiments.model import Case, sample

q, u = sample(Case(), np.random.default_rng(42), 1.0)
status, direction = estimate(q, u, load_model())
print(status, direction)
```

输入为相同形状的 N × 3 归一化透视点和光流，末列分别为 1 和 0，光流按帧计，当前批量路径要求 N ≥ 9。输出为场景点相对相机的单位平移方向。失败时保留状态并返回空值。连续调用可复用标定表。

### 编译论文

采用 IEEE 官方 [Conference Template](https://www.overleaf.com/latex/templates/ieee-conference-template/grfzhhncsfqn) 的 `IEEEtran` conference 模式和同名 BibTeX 样式。安装 TeX Live 的 `texlive-publishers`、`texlive-latex-extra`、`texlive-fonts-recommended` 与 `latexmk` 后执行

```bash
cd paper
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```

英文稿署名暂用 GitHub 账号，未填写未经确认的姓名和单位，未投稿。
