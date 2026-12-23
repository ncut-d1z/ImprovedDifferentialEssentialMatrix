# 从光流协方差到两种平移估计的融合增益

这里的未知量是单位平移方向 $d$。输入为标定透视点 $q_i=(x_i,y_i,1)^T$ 和光流 $u_i=(a_i,b_i,0)^T$。角度计算内部使用弧度。式号 (50)、(61)–(67) 沿用 [Ma、Košecká 和 Sastry (2000)](https://doi.org/10.1023/A:1008124507881)。实现见 [propagation.py](propagation.py)，基于模拟标定的原方法仍在 [fusion.py](fusion.py)。

## 1. 为什么知道两种估计还不够

在 $x=v_0$ 处选正交切平面基，行向量组成 $F\in\mathbb R^{2\times3}$，满足 $Fx=0$、$FF^T=I_2$。记 $L_x(h)$ 为 $\log_x(h)$ 在 $F$ 中的坐标。令

$$
\delta=L_x(v^*),\qquad t=L_x(d),\qquad e_0=-t,\qquad e_*=\delta-t .
$$

每帧能直接计算 $\delta=e_*-e_0$，无法直接计算 $t$。两个误差都加同一个随机量不会改变差值。因此仅靠分歧，即使知道它的完整分布，也无法唯一确定两种误差各自的二阶矩。两估计来自同一次 SVD，候选又通过 $v_0$ 筛选，交叉项通常不能省略。

在一个给定统计总体内定义

$$
A=E[e_0e_0^T],\qquad B=E[e_*e_*^T],\qquad C=E[e_0e_*^T].
$$

三者均为 $2\times2$。$A,B$ 对称半正定，$C$ 一般不对称。单个角误差大小的 Pearson 相关系数无法替代 $C$。论文用 $B_*$ 避免与设计矩阵的子块混淆。这里的二阶矩没有减均值。

## 2. 从均方误差推导 K

仅考虑经过原点的线性修正 $z=K\delta$，最终方向为

$$
\hat d=\cos\|z\|\,x+\frac{\sin\|z\|}{\|z\|}F^Tz .
$$

零修正按连续极限取 $\hat d=x$。在共同坐标系中，误差为 $z-t=e_0+K\delta$。展开需要两项

$$
G=E[\delta\delta^T]=A+B-C-C^T,\qquad E[e_0\delta^T]=C-A.
$$

交叉乘积的另一顺序给出 $C^T-A$。令 $D=A-C$，得到

$$
\begin{aligned}
\mathcal L(K)&=E[\|e_0+K\delta\|^2]\\
 &=\operatorname{tr}A-2\operatorname{tr}(KD^T)+\operatorname{tr}(KGK^T),\\
\mathrm d\mathcal L&=2\operatorname{tr}\big[(KG-D)^T\mathrm dK\big].
\end{aligned}
$$

因此正规方程是 $KG=D$。亦可从 $E[(e_0+K\delta)\delta^T]=0$ 得到，表示剩余误差与可用于修正的分歧正交。$G$ 半正定，二次目标凸。若 $Ga=0$，则 $E[(a^T\delta)^2]=0$，故 $a^T\delta=0$ 几乎处处成立，从而 $Da=0$。即使 $G$ 奇异，正规方程也相容。全部解为

$$
K=DG^\dagger+Z(I-GG^\dagger).
$$

任意矩阵 $Z$ 作用于没有观测变化的方向。最小 Frobenius 范数解为 $K_0=DG^\dagger$。代回可得

$$
\mathcal L(K)=\mathcal L(0)-\operatorname{tr}(DG^\dagger D^T)
 +\operatorname{tr}[(K-K_0)G(K-K_0)^T].
$$

这个保证针对给定总体、真实二阶矩、无正则化的切平面平方损失。它没有保证有限样本的均值方向偏差或平均角误差也下降。若 $e_*=3e_0$，则 $\delta=2e_0$，取 $K=-I/2$ 可消除误差。若 $e_*=e_0$，则 $\delta=0$，无从修正。若限制 $K=kI$，最优标量为 $\operatorname{tr}(A-C)/\operatorname{tr}(G)$，分母为零时可取零。

实际计算用 $G+0.005\operatorname{tr}(G)I$ 稳定求解，再将 K 的奇异值上限设为 1，限制修正幅度。直接调用 Python 的 gain(P, guarded=False) 可得到未正则化的最小范数解。限幅后的矩阵无上述总体最优性承诺。

## 3. 没有真值时的两个统计问题

- 原方法按可观测特征划分场景，在每个分组用有真值的训练数据求联合二阶矩，再保存增益。推理时查表，无需真值。结果依赖标定场景的分布。
- 解析方法固定当前场景，在相同点和无噪声流附近研究光流扰动造成的误差。实际把当前观测代入线性化点。所求量是该场景的局部联合协方差，条件与查表法不同。它无需模拟标定。模拟只用于检验。

假设误差均值为 $b_i$，中心协方差为 $P_{ij}$。严格关系为

$$
A=P_{00}+b_0b_0^T,\quad B=P_{**}+b_*b_*^T,\quad C=P_{0*}+b_0b_*^T.
$$

在理想模型、无噪声解正确、零均值扰动、分支稳定时，线性误差均值为零，故可用下文的传播结果近似三个矩阵。曲率偏差、误匹配、错误定号和候选跳变都可能违反这个近似。若已知偏差并允许仿射修正，可对中心化误差求增益，取 $z=-b_0+K(\delta-b_*+b_0)$。本文实现不假定已知这些偏差。

## 4. 观测噪声如何进入九维拟合

将像素光流误差按点堆为 $\epsilon=(\delta u_{1x},\delta u_{1y},\ldots)^T\in\mathbb R^{2N}$，记 $\Sigma=\operatorname{Cov}(\epsilon)$，单位为 (px/帧)²。方形像素、焦距 $f$ 时，归一化流的第三分量恒为零。单点嵌入矩阵 $T=[I_2\ \ 0]^T/f$ 给出 $T\Sigma_{ii}T^T$。它是三阶矩阵，若原二维协方差正定则秩恰为二。这样无需对奇异的三阶矩阵直接求逆。非方形像素或不同坐标系要换成相应标定雅可比。

记设计矩阵为 $H$，对应论文的测量矩阵。其第 $i$ 行及微分为

$$
\begin{aligned}
H_i&=(-b_i,a_i,x_i b_i-y_i a_i,x_i^2,2x_i y_i,2x_i,y_i^2,2y_i,1),\\
\mathrm d H_i&=f^{-1}(-\epsilon_{iy},\epsilon_{ix},x_i\epsilon_{iy}-y_i\epsilon_{ix},0,\ldots,0).
\end{aligned}
$$

设 $M=H^TH$，最小特征值 $\mu$ 单重，$e$ 为对应单位向量，统一符号使其前三维和已定号 $v_0$ 一致。微分 $Me=\mu e$ 得

$$
(M-\mu I)\mathrm de=-(\mathrm dM-\mathrm d\mu I)e,\qquad e^T\mathrm de=0 .
$$

在 $e^\perp$ 上求逆，消去 $\mathrm d\mu$ 项，得到

$$
\mathrm de=-(M-\mu I)^\dagger
  \left((\mathrm dH)^T H+H^T\mathrm dH\right)e.
$$

代码直接用其他八个右奇异向量和平方奇异值之差构造逆算子。只在无噪声且 $He=0$ 时才可忽略 $(\mathrm dH)^THe$。令 $c=\|e_{1:3}\|$，$g=e/c$，归一化要同时作用于九个分量

$$
\mathrm dg=\frac{1}{c}\left(I_9-g[\,v_0^T\ \ 0_{1\times6}\,]\right)\mathrm de.
$$

前三项是 $\mathrm dv_0$。后六项按 $(11,12,13,22,23,33)$ 填入对称矩阵 $\mathrm dS$。这里没有再次把非对角项除以二。

## 5. 对特殊对称投影和候选分解求导

设原始 $S$ 的特征值 $l_1>l_2>l_3$，单位特征向量为 $p_i$。微分特征方程，再分别投影到自身与其余特征向量，可得

$$
\mathrm dl_i=p_i^T(\mathrm d S)p_i,\qquad
\mathrm dp_i=\sum_{j\ne i}p_j\frac{p_j^T(\mathrm dS)p_i}{l_i-l_j}.
$$

按原文 Remark 1 和式 (63)，置 $u=\max(l_1,0)$、$w=\min(l_3,0)$。在固定分支上有 $\mathrm du=\mathbf1_{l_1>0}\mathrm dl_1$、$\mathrm dw=\mathbf1_{l_3<0}\mathrm dl_3$。于是

$$
\sigma_1=(2u+l_2-w)/3,\qquad
\sigma_3=(2w+l_2-u)/3,\qquad
\lambda=\sigma_1-\sigma_3.
$$

三个微分取相同的线性组合。两个极端特征向量的符号局部选为与 $v_0$ 内积为正。这对应最大化式 (66) 中候选与 $v_0$ 的一致性。在符号稳定时

$$
v^*=\alpha p_1+\beta p_3,\quad
\alpha=\sqrt{-\sigma_3/\lambda},\quad
\beta=\sqrt{\sigma_1/\lambda}.
$$

$$
\begin{aligned}
\mathrm d\alpha &=\frac{\alpha}{2}\left(\frac{\mathrm d\sigma_3}{\sigma_3}-\frac{\mathrm d\lambda}{\lambda}\right),\\
\mathrm d\beta &=\frac{\beta}{2}\left(\frac{\mathrm d\sigma_1}{\sigma_1}-\frac{\mathrm d\lambda}{\lambda}\right),\\
\mathrm dv^*&=p_1\mathrm d\alpha+\alpha\mathrm dp_1+p_3\mathrm d\beta+\beta\mathrm dp_3 .
\end{aligned}
$$

这里揭示了两种估计精度差异的一个机制。与直接取前三维相比，第二条路径还会受对称矩阵特征值间隙以及平方根系数影响。共线的无噪声解出现重根或零系数，普通微分不再适用。含噪场景可能表面上已分裂出单根，也只能解释当前分支。

## 6. 共同切平面与传播

在无噪声共同解处，$v_0=v^*=d$。对 $L_{v_0}(h_i)-L_{v_0}(d)$ 微分时，两项中基点变化的一阶项互相抵消，基底变化乘以零。故两种误差在共同切平面的微分分别为 $F\,\mathrm dv_0$、$F\,\mathrm dv^*$。不能因为当前图表把 $v_0$ 放在原点就把 $J_0$ 设为零。

实际观测下两解常不重合。固定当前图表的中心 $x$ 和基底 $F$，对变化的估计方向 $h$ 求导。令 $r=x^Th$、$s=\sqrt{1-r^2}$、$\phi=\arccos r$，则

$$
L_x(h)=\frac{\phi}{s}Fh,\qquad
D_hL_x=\frac{\phi}{s}F+\frac{\phi r-s}{s^3}(Fh)x^T.
$$

在 $h=x$ 时对切向扰动取极限 $F$。这一步是局部近似，固定当前图表并不等于已知有限噪声时真方向的移动图表误差。

令 $U_i=\partial h_i/\partial\epsilon$，对每个像素流分量分别在上面的微分式中置单位扰动即可得到各列，无需实际加噪或重复拟合。代码以矩阵运算同时计算全部列。设 $J_0=FU_0$、$J_*=(D_hL_x)|_{h=v^*}U_*$，均为 $2\times2N$。联合传播为

$$
\begin{bmatrix}A&C\\C^T&B\end{bmatrix}
\simeq
\begin{bmatrix}J_0\\J_*\end{bmatrix}
\Sigma
\begin{bmatrix}J_0\\J_*\end{bmatrix}^T .
$$

于是 $A\simeq J_0\Sigma J_0^T$，$B\simeq J_*\Sigma J_*^T$，$C\simeq J_0\Sigma J_*^T$。等价地，设 $J_\delta=J_*-J_0$，则

$$
K_0\simeq -J_0\Sigma J_\delta^T(J_\delta\Sigma J_\delta^T)^\dagger .
$$

若 $\Sigma=\sigma^2 I$，任意正的整体尺度都会约去。按迹正则化保留了这一性质。绝对方差仍决定预测不确定度和小扰动近似是否可信。若光流相关或各向异性，须提供相对协方差结构。若图像坐标也有噪声，应把坐标与光流拼成联合观测，补上所有单项式和叉积对坐标的导数及交叉协方差。当前接口假设坐标准确。

## 7. 检验能说明什么

1. [中心差分](results/propagation/derivatives.csv)在 5 种角度、3 个噪声档对固定图表下的所有 100 列逐项检验。分母为差分雅可比的 Frobenius 范数。最大相对差异为 $3.80\times10^{-8}$。这只检验导数。
2. [固定点云重复加噪](results/propagation/validation.csv)在干净流上计算预测协方差，再用相同图表中有效结果的中心样本协方差作参照。每格尝试 20,000 次，采用 Frobenius 差除以样本协方差范数。相关模式的噪声为 $\sigma^2[0.9 I_N\otimes Q+0.1\mathbf1\mathbf1^T]$，$Q$ 的对角元为 1 和 1.8，非对角元均为 0.35。不同档复用相同基础样本。
3. 实际[比值](results/propagation/ratio.csv)、[夹角](results/propagation/angle.csv)与[随机轴](results/propagation/isotropic.csv)比较在每个带噪观测上求 Jacobian，给解析估计器的协方差取单位阵。检验代码才使用真值。模拟标定表仅用于对照组。结果列中 analytic 是解析法，independent 是令其交叉块为零的消融。正的 gain_vs_v0 代表逐次平均角误差降低，区间是同次差值的逐档正态近似，未做多重比较校正。

对 R = 5 的那一组固定点，0.1 px 时联合协方差的相对误差为 0.53%，1 px 已达 28.8%。R = 1、1 px 时达到 97.9%。成功的方向修正不意味着可以直接把这些矩阵当作准确的滤波观测协方差。当前保护只处理可检测的数值奇异，无法保证噪声不会导致分支变化。Ma 本身失败时保留失败状态。若仅导数无法稳定计算，方向回退到 $v_0$，此时返回的零矩阵是占位值，不能解释为没有误差。

## 8. 一帧可复算的数字

取比值实验第 0 组第 0 个场景、R = 5。下面生成观测时使用深度和运动参数。调用估计器时只传归一化点、光流和单位像素方差。默认焦距与本实验相同。

~~~python
from propagation import estimate
from experiments.ratios import clouds, observe

q, depth, noise = clouds(0)
u = observe(q, depth, noise, 5)
status, direction, info = estimate(q[0], u[0], covariance_px=1.0)
print(status, direction, info)
~~~

以 $\mathrm{rad}^2$ 为单位，保留约五位有效数字

$$
A\simeq 10^{-4}
\begin{bmatrix}0.68602&-0.31196\\-0.31196&4.9185\end{bmatrix},
\quad B\simeq 10^{-4}
\begin{bmatrix}109.13&10.601\\10.601&107.70\end{bmatrix}.
$$

$$
C\simeq 10^{-4}
\begin{bmatrix}0.088873&1.3736\\1.2682&-19.998\end{bmatrix},
\quad K\simeq
\begin{bmatrix}0.006158&-0.011257\\-0.025487&0.163137\end{bmatrix}.
$$

可见交叉块并不对称。这里给出带保护的增益。两方向分歧为 $(-0.234995,0.115897)^T$ rad，实际修正仅为 $(-0.002752,0.024896)^T$ rad。用真值在最后评分，这一帧的 $v_0$、$v^*$、融合角误差分别为 1.350°、14.094°、0.309°。此例只演示计算，方法优劣应看整组统计。
