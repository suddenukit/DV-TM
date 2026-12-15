# 零角度管道 DW 的第一层快速 Fourier 成像：可行性调研

日期：2026-09-25。范围：均匀液体、零角度发射、第一层及 frontwall。

## 结论

可以利用极坐标将理想零角度 DW 的发射相位写成径向线性相位，但这并不把完整收发成像问题精确变成常系数平面波问题。需要同时处理：

1. 极坐标接收传播算子随半径变化；
2. 实际接收阵列是直线，不能把通道的横坐标重新标为角度就当成圆弧阵列。

最值得验证的方案是：直线接收面到圆弧参考面的波场转换，加上保留曲率累计相位的分带极坐标 TM 类重建。若只需要 frontwall 附近的窄 ROI，可先尝试一个径向带。其速度优势取决于前面的波场转换代价，尚未用实际 RF 数据验证。

另有已发表的 DW/PW 走时匹配坐标变换，可以直接沿用平面波 Fourier 核，但初步几何计算表明，全孔径下不能直接假定它适合当前宽孔径浅层场景。

## 1. 本项目的几何前提

依据用户提供的 `D:/research/IUS2026/pipe_bf/7552.pdf` 第 2 页和 Fig. 1、Fig. 2：

- 发射延时根据名义几何和名义液体声速设计。
- 零角度时，名义波前为与管道内壁同心的圆形波前，虚拟源在名义管心。
- 非零角度的恒定入射角发射不严格等于单一圆形虚拟源。本笔记不推广到这种情况。
- 探头偏移和液体声速偏离设计值时，实际波前与实际管壁不再保证同心。

先取理想对准情况，令探头中心为 `(0,0)`，向下为正深度，内壁半径为 R，名义 standoff 为 h，a=R-h。虚拟源/管心为 `(0,-a)`。

极坐标变换为

$$
r=\sqrt{x^2+(z+a)^2},\quad
\phi=\operatorname{atan2}(x,z+a),\quad
q=r-a.
$$

反变换为 `x=r sin(phi), z=r cos(phi)-a`。管壁是 `r=R`，发射等相位面是 `r=constant`。

在理想虚拟源的走时模型下，扣除固定发射时间基准后：

$$
T_{\rm Tx}(r)=\frac{r-a}{c_1}=\frac q{c_1}.
$$

因此，发射相位可以写成 `exp(i k q)`，k=omega/c1。这是相位层面的“拉直”；二维圆柱波仍有几何扩散，有限孔径还会带来角向振幅变化和衍射。

## 2. 为什么不能直接把 x 换成 phi 后运行原 TM

以下是从均匀介质 Helmholtz 方程得到的推导，采用角波数 k，单位 rad/m，不采用代码中以 cycles/m 表示的 Kx。

$$
P_{rr}+\frac1rP_r+\frac1{r^2}P_{\phi\phi}+k^2P=0.
$$

定义 `u=sqrt(r) P` 消去一阶径向导数，再对角度作 Fourier 变换；以 m 表示角向波数，变换核为 `exp(i m phi)`：

$$
u_m''(r)+\left[k^2-\frac{m^2-1/4}{r^2}\right]u_m(r)=0.
$$

有限角度窗口下 m 是离散 Fourier 采样的角向波数，不应未经尺度换算直接使用 FFT bin 编号。完整 2pi 周期展开时 m 才是整数阶次。

高频、远离掠射/转向条件时，一程径向波数近似为

$$
k_r(r;m,k)\simeq\sqrt{k^2-m^2/r^2}.
$$

它依赖 r，因此不能用一个与深度无关的 Kq 精确描述全部接收传播。发射波主要是径向传播，并不意味着散射后的接收波只含 m=0。

对数极坐标也没有消除这个问题。设 `rho=ln(r/a)`，则

$$
P_{\rho\rho}+P_{\phi\phi}+k^2a^2e^{2\rho}P=0.
$$

它把几何系数转化成随 rho 变化的等效波数，适合波场外推，但仍不能直接使用常系数的一次 Stolt/TM 映射。

## 3. 实际接收面必须处理

直线阵列元素位于 `(xe,0)`，对应

$$
r_e=\sqrt{a^2+x_e^2},\qquad
\phi_e=\arctan(x_e/a).
$$

这些元素不在同一半径上。按本文参数 `R=193.675 mm, h=20 mm, L=76.5 mm`，中心到边缘的 re 相差约 `4.162 mm`，不能作为单纯的非均匀角采样忽略。

若要应用标准极坐标角谱，需要先求出某个共同圆弧 `r=r0` 上的复数接收波场。这是波场 redatuming，不是图像插值，也不只是每通道乘一个时间延迟。

一种可验证的参考实现是在直线阵列上对 x 作 FFT，用均匀液体中的 Cartesian angular spectrum 把场计算到圆弧上。采用时间因子 `exp(-i omega t)`，对向探头传播的接收波可写为

$$
P(r_0,\phi,\omega)=\int D(k_x,\omega)
e^{i k_x r_0\sin\phi-i\sqrt{k^2-k_x^2}(r_0\cos\phi-a)}dk_x.
$$

这采用单向传播假设；需要保留正确的传播分支、频带、有效孔径和消逝波处理。直接矩阵求和的代价可能较高，预计算只能减少重复设置成本，并不会消除矩阵乘法本身。

若把 r0 选在所有接收元素之外，对本几何可取 `r0 >= max(re)`，圆弧中心位于探头下方约 4.162 mm。该方案适合其外侧的 frontwall ROI；不能不加处理地覆盖探头到圆弧之间的全部浅层区域。

## 4. 建议研究：保留累计曲率相位，再做局部 TM 映射

以下是针对本项目的候选推导，不是已经验证的算法。

假定已得到圆弧 r0 上的数据，且发射相位在 phi 方向不变。忽略振幅项，在高频径向近似下，收发累计相位为

$$
\Phi_m(k,r)=k(r-r_0)+\int_{r_0}^{r}\sqrt{k^2-m^2/\rho^2}\,d\rho.
$$

发射从 a 到 r0 的固定时间基准须另行一致地补偿。积分有解析原函数：

$$
J(r)=\sqrt{k^2r^2-m^2}-|m|\arctan\frac{\sqrt{k^2r^2-m^2}}{|m|},
\quad \Phi_m=k(r-r_0)+J(r)-J(r_0).
$$

`m=0` 用极限 `J(r)=kr`；整个路径需满足 `kr>|m|`。接近转向点时不使用这一近似，改用合适的圆柱波传播模型或限制角谱。

在目标径向带中心 rc 附近展开：

$$
\Phi_m(k,r)\simeq\Phi_m(k,r_c)+(r-r_c)K_c,
\qquad K_c=k+\sqrt{k^2-(m/r_c)^2}.
$$

这就产生了与零角度平面波 TM 相同形式的映射。其反解为

$$
k=\frac{K_c^2+(m/r_c)^2}{2K_c}.
$$

建议流程：

1. 对 RF 做时间 Fourier 变换，统一发射时间基准。
2. 将直线阵列接收波场转换到共同圆弧 r0。
3. 在均匀角度网格上做 Fourier 变换，得到 D(m,omega)。
4. 对目标径向带，先补偿累计相位 `Phi_m(k,rc)`。
5. 按上面的关系重采样到均匀 Kc，并一致处理 Jacobian、传播振幅及 Fourier 正负号。
6. 通过谱反演得到 `(phi,r-rc)` 图像，再映射回 `(x,z)`。
7. 全液体层需要多个径向带，带之间重叠加窗；frontwall 的窄 ROI 可先只用一个带。

关键是补偿完整的 `Phi(rc)` 后才作局部线性化，不能把从探头到目标的全部累计传播都粗略替换为同一半径的平面传播。

二阶径向相位误差可用下式预估：

$$
|\Delta\Phi|\simeq
\frac{m^2(r-r_c)^2}{2r_c^3\sqrt{k^2-m^2/r_c^2}}
=\frac{k\sin^2\beta}{2r_c\cos\beta}(r-r_c)^2,
$$

其中 beta 是接收角谱在 rc 处相对于径向的传播角，不能用发射 DW 的张角代替。

例如 `fc=4 MHz, c1=1470 m/s, rc=193.675 mm` 时，径向半带宽 2 mm、接收角 beta=30 deg 对应二阶误差约 0.051 rad；beta=50 deg 时约 0.161 rad。这只是局部相位线性化误差，尚不包含 redatuming、有限孔径、幅度近似及虚拟源模型的误差。

## 5. 最直接的已有 DW/PW 坐标变换

Zhang et al. (2016) 通过匹配 DW 与 PW 的收发走时及其对接收位置的一阶导数，建立坐标变换。处理形式是平面波 Fourier 重建后作图像坐标校正；文中应用于 Lu 和 Fourier-slice 两种方法，而非证明任意 TM/ERM 内核都可直接替换。

零角度、虚拟源 `(0,-a)` 时，该走时匹配可简写为

$$
L_T=\sqrt{x^2+(z+a)^2}-a,\quad d=\sqrt{x^2+z^2},
\quad b=\frac{L_T+d}{z+d},\quad (x_p,z_p)=(bx,bz).
$$

它匹配

$$
T_D(x_e)=\frac{L_T+\sqrt{(x-x_e)^2+z^2}}{c_1}
$$

与

$$
T_P(x_e)=\frac{z_p+\sqrt{(x_p-x_e)^2+z_p^2}}{c_1}
$$

在 `xe=0` 处的值和一阶导数，不保证整个接收孔径一致。对已形成图像作坐标变换可以校正位置，但无法一般性地恢复因残余接收相位误差而损失的聚焦。

为检验本几何，按 `R=193.675 mm, h=20 mm, 256 channels, pitch=0.3 mm, c1=1470 m/s, fc=4 MHz`，把目标点放在理想 frontwall。直接逐元素计算上述两种走时，得到以下全孔径最大路程误差 `max |c1(TD-TP)|`：

| 目标横向位置 | 最大路程误差 | 相对于波长 0.3675 mm |
| --- | --- | --- |
| 0 mm | 数值精度内为 0 | 0 |
| 10 mm | 0.117 mm | 0.319 lambda |
| 20 mm | 0.611 mm | 1.662 lambda |
| 30 mm | 1.343 mm | 3.654 lambda |
| 38.25 mm | 1.491 mm | 4.057 lambda |

这是自行计算的几何误差，不是 RF 数据成像结果。全孔径最大值没有使用实际接收权重；平滑壁面的镜面回波通常不会等权使用所有通道，所以不能据此直接推断实测 wall 图像质量。但它足以说明该近似不保证全视野点目标的相干聚焦。

## 6. 文献与可复用代码

- Zhang et al., “Extension of Fourier-Based Techniques for Ultrafast Imaging in Ultrasound With Diverging Waves,” IEEE TUFFC 63(12), 2125-2137, 2016. DOI: 10.1109/TUFFC.2016.2616300. [作者公开全文](https://www.creatis.insa-lyon.fr/~bernard/publis/uffc_2016_zhang.pdf)。直接对应 DW/PW 走时匹配与坐标校正路线。
- Ali and Dahl, “Angular spectrum method for curvilinear arrays: Theory and application to Fourier beamforming,” JASA Express Letters 2, 052001, 2022. DOI: 10.1121/10.0010536. [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9119002/)、[作者代码](https://github.com/rehmanali1994/CurvilinearAngularSpectrumMethod)。给出极坐标角谱和 TX/RX 波场相关成像；其数据边界为圆弧阵列，不能直接视为本项目直线阵列的即插即用实现。
- Skjelvareid et al., “Internal pipeline inspection using virtual source synthetic aperture ultrasound imaging,” NDT & E International 54, 151-158, 2013. DOI: 10.1016/j.ndteint.2012.10.005. [论文](https://www.sciencedirect.com/science/article/pii/S0963869512001375)、[Synaptus 代码](https://github.com/mh-skjelvareid/synaptus)。CPSM 对圆柱采集面成像有直接参考价值；其合成孔径采集和成像条件需要转换后才能用于单次 DW。

Ali 的方法是极坐标外推路线，Zhang 的方法是保留平面波 Fourier 核的近似坐标路线。它们分别支持本问题的两个方向，但均不能单凭引用证明本笔记提出的分带方案已经有效。

## 7. 计算量与实验判据

单次平面波 TM 的主要代价是二维 FFT 和频谱重采样，通常约为 `O(Nf Ntheta log(Nf Ntheta))`。逐径向点累加极坐标频谱相位通常有 `O(Nr Nf Ntheta)` 项；理想轴对称 TX 下可以先在频率上求和，再对角向做 IFFT，无需照搬一般 TX/RX 外推的全部运算。

分带方案以有限个局部 TM 替代完整径向求和，但必须计入直线到圆弧转换、零填充、重采样和带间拼接的代价。不能在未计入这些步骤前声称比现有 TM 更快。

优先验证顺序：

1. 名义均匀液体、理想零角度虚拟源，中心和边缘点目标以及完整圆弧壁面。
2. 分别对比精确几何 DAS、现有 TM 校正、Zhang 坐标校正、极坐标外推和分带极坐标 TM。
3. 报告走时相位残差、点扩散函数宽度、位置误差、wall 连续性和总运行时间。
4. 再加入 `zErr=2.04 mm, xErr=-0.23 mm`，保持实际 TX delays 不变。此时不应把实际管心自动当成发射虚拟源。
5. 若使用候选 c1，先核对按名义 c0 生成的延时是否仍可用同一个圆形虚拟源近似；必要时使用实际延时计算 TX 波场。

本次未修改现有 MATLAB 文件，未运行实际 RF 成像；数值结果仅来自明确给出的几何走时公式及局部相位误差公式。
