# 零角度与非零角度 DW 的 TM 成像：定义、角度补偿及坐标变换

更新日期：2026-11-17（初稿：2026-11-05）。

本文合并关于零角度与非零角度 DW、迁移前角度补偿、时间参考以及单次 TM + warp 的讨论，并统一所有主要符号。本次补充定义的由来、传播几何直觉及近似项的位置；只更新文档，不修改成像代码。

## 1. 结论与适用范围

**当前 TM 核心支持倾斜平面波；将它用于 DW 时，近似来自发射波场模型以及后续曲率校正，而不是 TM 核心只能处理零角度。**

当前相关代码：

- [script_DW_TMa_LdL_misalignment.m](../script_DW_TMa_LdL_misalignment.m)：选择零角度数据，执行第一层与第二层 L 模式成像。
- [script_DW_TMa_TdT_misalignment.m](../script_DW_TMa_TdT_misalignment.m)：分别处理负、正角度数据，执行第一层与第二层 T 模式成像。
- [f_LayerTMa_BdB1.m](../f_LayerTMa_BdB1.m)：原始第一层 TM 及两步曲率校正，本文第 8 至 10 节分析的旧方法。
- [f_LayerTMa_BdB1_DW.m](../f_LayerTMa_BdB1_DW.m)：当前上述两个脚本调用的第一层 TM + 单次角度相关 warp。
- [script_DW_oslo_phantom.m](../script_DW_oslo_phantom.m)：均匀声速医学仿体的零角度 TM + warp。
- [script_DW_oslo_phantom_compound.m](../script_DW_oslo_phantom_compound.m)：逐发射 TM + warp，再对复数图像进行相干合成。

它们是同一算法分别处理不同发射角度，不是一次迁移同时重建所有发射。

本文讨论二维、均匀声速第一层及 frontwall 成像，也适用于采用均匀声速假设的医学仿体；采用单程接收传播和单一发射走时相位模型。暂不处理钢层折射、模式转换、多次散射及完整振幅反演。发射振幅、有限孔径衍射及多个相干到达可能使单一走时模型不再充分。

当前实现的近似方案是：

> 保留迁移前的角度补偿与倾斜平面波 TM，用角度相关的单次坐标查询替代现有两步曲率校正；只有剩余相位误差不可忽略时，才增加多参考相位校正。

## 2. 坐标、几何与声速定义

### 2.1 探头坐标与管壁坐标

以探头中心为坐标原点。横向为 x，深度 z 正方向指向被检管壁。接收阵元位于 (x_r, 0)，成像点位于 (x, z)。

| 符号 | 含义 | 代码对应或单位 |
|---|---|---|
| x_r | 接收阵元横坐标 | 原始通道对应的 `x_axis` 或 `s_axis`，m |
| x, z | 输出像素的物理坐标 | `x_axis`、`z_axis`，m |
| R | 管道内半径 | `pipe_IR`，m |
| h_0 | 名义 standoff | `standoff`，m |
| z_err, x_err | 当前代码约定的轴向、横向偏差 | `zErr`、`xErr`，m |
| h | 含轴向偏差的中心参数 | `layer1 = h_0 + zErr`，m |
| a_0 | 名义设计中心到探头的轴向距离 | R - h_0，m |
| a_g | 用于当前实际管壁几何的轴向偏置 | `zOffset = R - h`，m |
| s(x) | frontwall 相对 h 的弧高 | `zAdj1`，m |

按当前代码的符号约定，实际管心为 (-x_err, -a_g)，frontwall 为：

$$
z_{\mathrm{fw}}(x)=\sqrt{R^2-(x+x_{\mathrm{err}})^2}-a_g.
$$

因此：

$$
s(x)=z_{\mathrm{fw}}(x)-h
=\sqrt{R^2-(x+x_{\mathrm{err}})^2}-R.
$$

这里 h 是管心正下方圆弧最高深度的参数，并不严格等于 x=0 处的 frontwall 深度；当 x_err 非零时，两者有差别。

**名义发射设计中心与实际管心必须区分。** 固定的发射延时不会因为估计出的 xErr 或 zErr 改变而自动更新。理想零角度发射的名义虚拟源为 (0, -a_0)，不能直接把它替换成实际管心。

### 2.2 声速与角度

| 符号 | 含义 |
|---|---|
| c_0 | 采集时设计发射延时采用的名义液体声速，脚本中的 `c0 = P.SOS` |
| c_1 | 重建时采用的液体声速，本文推导中记为 c |
| theta_0 | 名义 DW 发射角，数据中的 `TXangles`；名义上相对管壁局部法线定义 |
| theta | 进入角度补偿和第一层 TM 的有效参考角，单位 rad |

脚本使用：

$$
\theta=\arcsin\left(\frac{c_1}{c_0}\sin\theta_0\right).
$$

当前两个脚本设置 c_1=c_0，因此 theta=theta_0。若 c_1 与 c_0 不同，这个公式只是参考倾斜角的调整，并不保证整个真实 DW 波场仍由同一个简单几何模型描述。

第一层调用前，脚本又设置 `params.c0 = c1`、`params.cB = c1`。因此函数内部的 `cB/c0` 为 1，不会再次改变该角度。函数字段 `params.c0` 表示前一传播介质声速，不能与脚本最初的采集声速变量 `c0` 混为一谈。

以下要求 cos(theta)>0，并仅保留传播波分量。

## 3. Fourier 约定、波数与时间参考

### 3.1 波数定义

本文数学推导使用 rad/m；MATLAB 原代码的空间频率使用 cycles/m，两者相差 2*pi。

| 符号 | 含义 | 单位 |
|---|---|---|
| f | 原始物理时间频率 | Hz |
| omega | 2*pi*f | rad/s |
| k | 液体总波数 omega/c | rad/m |
| p | 角度补偿前，与接收坐标 x_r 共轭的横向波数 | rad/m |
| kappa | 角度补偿后，与 x_r 共轭的横向波数 | rad/m |
| gamma | 接收传播的轴向波数 | rad/m |
| K | TM 的收发累计轴向波数 | rad/m |
| nu | 重采样后的人工 TM 频率坐标，不是原始物理频率 f | Hz |
| eta | 与均匀 K 网格共轭的中间图像纵坐标 | m |

时间与横向 Fourier 变换采用负指数，逆变换采用正指数：

$$
D(x_r,\omega)=\int d(x_r,t)e^{-i\omega t}\,dt,
\qquad
\widehat D(p,\omega)=\int D(x_r,\omega)e^{-ipx_r}\,dx_r.
$$

对正频率，接收传播项为：

$$
\gamma=\sqrt{k^2-p^2},\qquad |p|<k.
$$

后文的 kappa 不等于原始接收波数 p；二者的区别正是迁移前角度补偿产生的。

### 3.2 时间参考不能省略

先定义模型发射参考下的等效发射距离：

$$
q_{\mathrm{Acq},\theta}(x,z)=cT_{\mathrm{TX,acq}}(x,z).
$$

它只包含发射部分，不包含像素到接收阵元的传播。由于发射时间零点不一定选在虚拟源发射时刻，q_Acq 通常是扣除了参考常数的距离，而不是完整的源到像素直线距离。管道非零角度模型中，它更一般地是走时场乘以声速。

令 t_RefOffset 为原始 RF 首采样点参考相对于上述模型参考的有效时间偏差，可包含采样起始及脉冲参考的影响。它不是必然等于纯硬件延迟。原始回波相对于首采样点的出现时间写为：

$$
t_{\mathrm{raw}}=\frac{q_{\mathrm{Acq},\theta}}{c}+T_{\mathrm{RX}}+t_{\mathrm{RefOffset}}.
$$

脚本乘以 exp(i*omega*t0_offset) 后，相当于提前 t0_offset。将处理后的回波时间重新写成 q_theta/c + T_RX，得到：

$$
\boxed{q_\theta(x,z)=q_{\mathrm{Acq},\theta}(x,z)
+c\left(t_{\mathrm{RefOffset}}-t_{0,\mathrm{offset}}\right).}
$$

这里增加或减少的是时间参考对应的等效长度，不是改变真实传播路径。本文旧稿的 t_e 即这一有效偏差；下文统一使用 t_RefOffset。

例如零角度理想虚拟源模型：

$$
q_0(x,z)=\sqrt{x^2+(z+a_0)^2}-L_{\mathrm{ref}}
+c(t_{\mathrm{RefOffset}}-t_{0,\mathrm{offset}}).
$$

L_ref 可以取虚拟源到最早发射阵元的距离，以匹配最小发射延时为零的约定。前面讨论中常见的 q_0=sqrt(x^2+(z+a_0)^2)-a_0，则采用探头中心参考且已正确消除统一时间偏移。

当前管道脚本通过中心通道早期包络最大值估计 t0_offset，同时使用 `qTheta = qAcq - c1*tauCenter`。这一组合隐含 tPeak 约等于 tauCenter + t_RefOffset。中心参考只是方便的时间零点选择，并不会把虚拟源在空间上移动到探头中心。

若每次令 `tRefOffset = tPeak - tauCenter`，再令 `t0_offset = tauCenter + tRefOffset`，它与直接令 `t0_offset = tPeak` 完全等价，不会提高稳定性。只有先从多个可靠测量中标定一个共同偏差，再固定该值，才改变了估计方式。峰值必须对应相同的物理事件；墙面反射、串扰传播或振铃可能使这个假设失效。

首采样点对应样本时间零点时，峰值索引换算应使用 `dt*(index-1)`。当前管道脚本的 `dt*(leftPeak+rightPeak)/2` 比该约定多一个 dt。不能任意调整 q_theta 的常数来强制 frontwall 对齐，再把对齐当成模型准确的证据。

对于 Oslo 数据，首采样点的有效时刻为 `initialTime`，采样轴为 `initialTime + (0:Nt-1)*dt`。负值表示首样本位于所采用的时间零点之前，并不能单独证明硬件在发射前开始采样。在不另加系统校正的当前模型中，t_RefOffset = -initialTime。脚本采用：

```matlab
t0_offset = -initialTime;
params.qTheta = qAcq;
```

这是因为 FFT 默认首样本时间为零，而正确的参考频谱为 `exp(-1i*2*pi*f*initialTime).*D_FFT`。已经在预处理修正后，不应在 qTheta 中重复扣除 initialTime。

## 4. 为什么角度补偿在迁移前进行

脚本中的核心操作为：

```matlab
tShiftMig = x_axis*sin(theta)/c1 + t0_offset;
Filter_F_x = exp(1i*2*pi*F0(:)*tShiftMig(:).');
D_F_x = D_F_x .* Filter_F_x;
```

将统一时间项也写出，对接收坐标 x_r 上的频谱进行调制：

$$
D_c(x_r,\omega)=D(x_r,\omega)e^{i\omega t_{0,\mathrm{offset}}}e^{ikx_r\sin\theta}.
$$

根据 Fourier 平移性质：

$$
\boxed{\widehat D_c(\kappa,\omega)
=e^{i\omega t_{0,\mathrm{offset}}}\widehat D(\kappa-k\sin\theta,\omega).}
$$

于是原始接收波数为：

$$
\boxed{p=\kappa-k\sin\theta.}
$$

公共时间因子不依赖 x_r，因此不改变 p 与 kappa 的映射。这里是频域相位乘法及横向波数平移，不是把时间频率 f 平移。它对一般 DW 数据同样成立，不要求输入是 PW。

在时间参考已按第 3.2 节处理后，对位于 (x,z) 的像素，所用成像核的相位为 p*x+k*q_theta+gamma*z。这里描述的是回传成像核，不是把记录数据的正向相位符号直接照搬。改用补偿后的变量后，它变成：

$$
\kappa x+k\left[q_\theta(x,z)-x\sin\theta\right]+\gamma z.
$$

这说明角度补偿改变了横向波数的组织方式。它不是简单把 DW 变成零角度波，也没有消除曲率。

在迁移前做补偿，是因为在 (x_r,omega) 域中只需逐点乘法。同样的操作也可以通过频谱域平移实现，但通常需要插值。不能删掉这一步而保持现有 Kz 映射不变，也不能把它无条件移到最终图像上。

## 5. 当前 TM 核心为什么支持非零角度

对于参考角为 theta 的平面波，采用匹配的时间原点后：

$$
q_{\mathrm{PW},\theta}(x,z)=x\sin\theta+z\cos\theta.
$$

角度补偿后，发射轴向相位为 k*z*cos(theta)，接收轴向波数为：

$$
\gamma=\sqrt{k^2-(\kappa-k\sin\theta)^2}.
$$

因此 TM 的轴向波数映射为：

$$
\boxed{K=k\cos\theta+\sqrt{k^2-(\kappa-k\sin\theta)^2}.}
$$

换成原代码的 cycles/m，就是：

```matlab
Kz = (F/cB).*(sqrt(1-(cB*Kx./F-sin(theta)).^2) + cos(theta));
Fnew = (cB/2)*Kz;
```

其中输入侧 `F` 为 f，`Kx` 为 kappa/(2*pi)，`Kz` 为 K/(2*pi)。实际函数先过滤不传播区域，再进行插值。

**迁移前的线性相位补偿与这里的 `Kx - F*sin(theta)/cB` 是配套操作，不是重复校正角度。**

TM 重采样完成后，数组仍使用数值相同的 `F` 网格，但其角色已变为人工坐标 nu：

$$
\nu=\frac{c}{2}\frac{K}{2\pi},\qquad K=\frac{4\pi\nu}{c}.
$$

所以在输出网格上，轴向空间频率 cycles/m 应使用 `2*F/cB`，不能再把输出 `F` 当作原始物理频率。

## 6. 一般 DW 的相位分解

### 6.1 定义角度相关的距离与坐标

从第 4 节的相位出发：

$$
\Psi_\theta=(\kappa-k\sin\theta)x+kq_\theta+\gamma z
=\kappa x+k(q_\theta-x\sin\theta)+\gamma z.
$$

因此自然定义：

$$
Q_\theta(x,z)=q_\theta(x,z)-x\sin\theta.
$$

Q_theta 是从实际等效发射距离中扣除参考 PW 的横向线性项，不是新的真实传播路径。除公共横向项 kappa*x 外，实际需要匹配的相位为：

$$
\Phi_\theta=kQ_\theta+\gamma z.
$$

在同一个物理像素处，gamma*z 也是 PW 与 DW 共有的接收项；二者的区别确实只来自发射距离。但是在将整个相位写成 TM 的 K 乘以某个查询深度时，需要保留接收项，因为改变查询深度会同时改变参考 PW 的发射与接收相位。

为提取 K = k*cos(theta) + gamma，先把发射项写成：

$$
\Phi_\theta=k\cos\theta\,a_\theta+\gamma z,
\qquad a_\theta=\frac{Q_\theta}{\cos\theta}.
$$

a_theta 是发射轴向相位对应的等效深度；PW 情况下 a_theta=z，DW 情况下一般不相等。为了将上述加权和拆成“波数和乘以坐标平均值”及“波数差乘以坐标差值”，定义：

$$
\boxed{y_\theta(x,z)=\frac12\left(z+\frac{Q_\theta(x,z)}{\cos\theta}\right),}
$$

$$
\boxed{\delta_\theta(x,z)=\frac{Q_\theta(x,z)}{\cos\theta}-z.}
$$

y_theta 是 a_theta 与 z 的平均值，delta_theta 是二者的差；两者都具有长度单位，不是波数或发射角。这里是除以 cos(theta)，不是乘以 cos(theta)。此定义是便于分离相位的一种选择，不表示存在一条深度为 y_theta 的真实声线路径。

若定义发射距离相对于参考 PW 的差：

$$
\Delta q_\theta=q_\theta-(x\sin\theta+z\cos\theta),
$$

则也可以写成：

$$
\boxed{y_\theta=z+\frac{\Delta q_\theta}{2\cos\theta},
\qquad \delta_\theta=\frac{\Delta q_\theta}{\cos\theta}.}
$$

因此 delta_theta 衡量的是带时间参考的发射距离失配，不仅仅是管壁曲率或几何弧高。所有定义和后续推导要求 cos(theta)>0。

### 6.2 恒等式的推导

由上述定义：

$$
Q_\theta=\cos\theta\left(y_\theta+\frac{\delta_\theta}{2}\right),
\qquad z=y_\theta-\frac{\delta_\theta}{2}.
$$

代入相位得：

$$
\Phi_\theta
=k\cos\theta\left(y_\theta+\frac{\delta_\theta}{2}\right)
+\gamma\left(y_\theta-\frac{\delta_\theta}{2}\right).
$$

因此：

$$
\begin{aligned}
\Phi_\theta
&=(k\cos\theta+\gamma)y_\theta
+\frac{\delta_\theta}{2}(k\cos\theta-\gamma)\\
&=K y_\theta+\epsilon_\theta,
\qquad \epsilon_\theta=\frac{\delta_\theta}{2}(k\cos\theta-\gamma).
\end{aligned}
$$

**这一步是代数恒等式，不需要小角度假设。** 但其出发点仍是已选定的发射走时和接收传播模型，并不意味着真实有限孔径波场被完整描述。

零角度时，Q_0=q_0，K=k+gamma，且：

$$
y_0=\frac{q_0+z}{2},\qquad \delta_0=q_0-z,
\qquad k-\gamma=\frac{\kappa^2}{K}.
$$

于是回到之前的表达式：

$$
\Phi_0=K y_0+\delta_0\frac{\kappa^2}{2K}.
$$

非零角度不能直接照搬最后这个零角度校正因子，因为：

$$
k\cos\theta-\gamma
=\frac{\kappa^2-2\kappa k\sin\theta}{K}.
$$

### 6.3 零角度的传播几何直觉：为什么是半和

假定统一时间参考已经正确匹配。对物理像素 (x,z)，选择正上方、位于 (x,0) 的接收位置，则接收距离为 z。DW 的累计走时为：

$$
T_{\mathrm{DW}}=\frac{q_0(x,z)+z}{c}.
$$

零角度 PW 模型中，深度 eta 的像素具有发射距离 eta 和垂直接收距离 eta，因此：

$$
T_{\mathrm{PW}}=\frac{2\eta}{c}.
$$

令这两种模型的走时相等，得到：

$$
\eta=\frac{q_0(x,z)+z}{2}=y_0(x,z).
$$

其直觉是：实际位于 (x,z) 的 DW 回波，在 PW 走时模型下对应哪个等效深度，就去 TM 图像的那个深度读取复数值，再将结果放回物理位置 (x,z)。这首先是垂直接收路径的走时匹配，不意味着完整有限孔径 TM 图像的所有能量都严格集中在该等效深度。

DW 相对于 PW 的额外发射距离为 Delta q=q_0-z，因此查询深度偏移为：

$$
y_0-z=\frac{\Delta q}{2}.
$$

**除以 2 不是只补了一半误差。PW 模型的深度增加 Delta z 时，发射与接收距离合计增加 2*Delta z，因此用 Delta q/2 的深度变化，恰好匹配额外的发射距离 Delta q。**

以虚拟源 (0,-a_0)、探头中心发射参考为例：

$$
q_0(x,z)=\sqrt{x^2+(z+a_0)^2}-a_0.
$$

轴线上 q_0=z，所以 y_0=z。离轴处 q_0>z，因此 y_0>z：从 PW 图像更深的位置读取，再放到较浅的真实深度 z。该表述的方向是“输出像素查询输入图像”，不能反过来理解为将输出像素推向更深处。

### 6.4 非零角度直觉及其边界

非零角度时，第 6.1 节已经给出：

$$
y_\theta-z=\frac{q_\theta-q_{\mathrm{PW},\theta}}{2\cos\theta}.
$$

它将 DW 相对于参考倾斜 PW 的额外发射相位，换成参考图像的等效深度偏移。在接收角谱分量满足 gamma 约等于 k*cos(theta) 时，参考 PW 的收发轴向波数和约为 2*k*cos(theta)，因此这一偏移可以匹配额外相位 k*Delta q_theta。

**这里的 cos(theta) 来自轴向波数投影，而不是每条真实声线的路径长度公式。** gamma*z 是固定横向坐标下的接收轴向相位；对于倾斜声线，不能将其单独解释为完整接收路程乘以 k。相位中的横向项也参与接收传播。

因此有传播几何直觉，但没有“一次深度插值就精确补偿所有收发声线”的几何结论。发射部分产生差异，warp 通过同时改变参考 PW 的收发相位来近似吸收差异；接收方向不同造成的未匹配部分正是 epsilon_theta。

## 7. 只做一次 TM 的近似方案

第 6 节的恒等式仍保留完整的模型相位。当前算法的近似发生在以下一步：

$$
e^{i\Phi_\theta}=e^{iK y_\theta}e^{i\epsilon_\theta}
\ \longrightarrow\ e^{iK y_\theta},
\qquad e^{i\epsilon_\theta}\approx1.
$$

也就是忽略剩余相位：

$$
\Delta\Phi_{\mathrm{res}}
=\epsilon_\theta
=\frac{\delta_\theta}{2}(k\cos\theta-\gamma).
$$

则有：

$$
\Phi_\theta\approx K y_\theta.
$$

令 S_theta(kappa,K) 为角度补偿、TM 重采样后的频谱，参考图像为：

$$
I_{\mathrm{TM},\theta}(x,\eta)
=\iint S_\theta(\kappa,K)e^{i(\kappa x+K\eta)}\,d\kappa\,dK.
$$

最终图像近似为：

$$
\boxed{I_{\mathrm{DW},\theta}(x,z)
\approx I_{\mathrm{TM},\theta}\left(x,y_\theta(x,z)\right).}
$$

eta 是 IFFT 的中间纵坐标，不会自动变成物理 z。上述表达式的意思是：对物理像素 (x,z)，去参考图像的 (x,y_theta(x,z)) 处查询复数值，再把结果放入该物理像素。

当前函数中的实现是：

```matlab
QTheta = qTheta - X*sin(theta);
yQuery = (Z + QTheta/cos(theta))/2;

IQdata = complex(zeros(size(Z)));
for ix = 1:Nx
    IQdata(:,ix) = interp1(etaAxis,IQ_TM(:,ix), ...
                          yQuery(:,ix),'spline',0);
end
```

`QTheta` 扣除参考 PW 的横向发射项；`yQuery` 给出每个物理像素对应的中间查询深度；`interp1` 在固定 x 列上查询复数值，越界返回零。`spline` 只是数值插值方法，本身没有增加声学传播校正。

**这一步不是将接收波场外推到 frontwall，也不是独立的发射传播算子。** 它调整的是已重建复数图像的坐标，不能据此把输出当作精确的曲面边界波场。

频谱变量替换严格来说还需要 Jacobian 及所选传播振幅权重。当前代码沿用原 TM 插值幅值；本文主要比较聚焦相位，不把它称作振幅准确反演。

### 7.1 近似条件

要求在保留的频带和有效接收角谱范围内：

$$
\left|\Delta\Phi_{\mathrm{res}}\right|\ll1.
$$

若令 gamma=k*cos(beta)，beta 为原始接收波数对应的角谱角，则：

$$
\Delta\Phi_{\mathrm{res}}
=\frac{k\delta_\theta}{2}\left(\cos\theta-\cos\beta\right).
$$

因此参考角接近接收角的轴向投影时，该近似较好。这个条件不是简单的“发射角小”，也不是说所有接收波都只有一个方向。

### 7.2 复杂度

设频谱网格大小为 M，输出像素数为 P，且 P 与 M 同量级。若 q_theta 可解析计算或已预计算，则：

- 输入 FFT、TM 重采样与逆变换：O(M log M)。
- 计算 q_theta、y_theta 及一次空间插值：O(P)。
- 每个发射角度的总成本仍是 O(M log M)，且只需要一套 TM 逆变换。

处理三个角度仍需三次成像。不能把每个像素遍历所有阵元求发射走时的成本隐藏起来；若用这种方法生成 q_theta，就不再是同样的单帧 TM 成本。

多参考相位校正是进一步提高精度的选项，不是这条单次 TM 路线的必要组成部分。

## 8. 原版两个曲率校正合起来做了什么

### 8.1 `zAdj` 相位乘法

原函数在重采样后执行：

```matlab
D_Kz_x(:,ix) = D_Kz_x(:,ix) .* ...
    exp(1i*2*pi*zAdj(ix)*F(:,1)/cB);
```

此时 F 的意义是 nu。由于 K=4*pi*nu/c，这个乘子等于：

$$
e^{iK s(x)/2}.
$$

因此对未校正的 TM 图像而言，它等价于：

$$
I_1(x,u)=I_{\mathrm{TM},\theta}\left(x,u+\frac{s(x)}2\right).
$$

### 8.2 最后一次 `zMig` 插值

原函数随后执行：

```matlab
zMig = sqrt((z_axis + zOffset).^2 ...
          - (x_axis(ix) + xErr).^2) - zOffset;
IQdata(:,ix) = interp1(zMig,IQdata(:,ix),z_axis,'spline',0);
```

令 u 为这次插值前的图像纵坐标，代码将样本定位到：

$$
z=\sqrt{(u+a_g)^2-(x+x_{\mathrm{err}})^2}-a_g.
$$

反过来，物理位置 (x,z) 对应的输入查询位置为：

$$
q_g(x,z)=\sqrt{(z+a_g)^2+(x+x_{\mathrm{err}})^2}-a_g.
$$

两步合起来就是：

$$
\boxed{I_{\mathrm{old},\theta}(x,z)
=I_{\mathrm{TM},\theta}\left(x,G(x,z)\right),
\qquad G=q_g+\frac{s(x)}2.}
$$

该等价关系描述连续算子及有效插值区域；实际有限数组的裁剪、样条插值和越界置零还会产生数值差异。

**G 与发射角无关，而 y_theta 通常与发射角有关。q_g 是当前管壁几何的重标定量，不应不加区分地当作真实 TX 传播距离 q_theta。**

## 9. 原方法与新模型的误差关系

原方法在给定像素上使用相位 K*G；所选发射走时模型要求的相位为 Phi_theta。二者相差：

$$
\boxed{\Phi_\theta-KG
=K(y_\theta-G)
+\frac{\delta_\theta}{2}(k\cos\theta-\gamma).}
$$

第一项是坐标模型误差：用固定的管壁 warp G 代替角度相关的 y_theta。

第二项是剩余相位误差：即使使用正确的 y_theta，单次 warp 仍未匹配所有接收波数分量。

这个分解仅讨论上述传播相位模型的误差，不包含噪声、有限孔径、发射模型失配、错误时间参考等其他来源。

## 10. 为什么原方法在不同角度的 frontwall 附近仍可能有效

先考虑理想同心、c_1=c_0 的情况，不将这个结论直接套到偏心管壁。

令 frontwall 上的角坐标为 phi，沿 x 增大方向的单位切向量为 t。恒定入射角 theta 意味着发射距离梯度在切向上的分量为 sin(theta)。圆弧长增量为 R*dphi，因此：

$$
\frac{dq_\theta}{d\phi}=R\sin\theta.
$$

又因 x=R*sin(phi)，所以：

$$
q_\theta(x,z_{\mathrm{fw}})=C_\theta+R\sin\theta\arcsin(x/R).
$$

这里 C_theta 是采用当前时间参考时的中心 frontwall 发射距离，不是可以随意丢掉的常数。

角度补偿后的距离为：

$$
Q_\theta(x,z_{\mathrm{fw}})
=C_\theta+\sin\theta\left[R\arcsin(x/R)-x\right].
$$

当 x/R 较小时：

$$
R\arcsin(x/R)-x=\frac{x^3}{6R^2}+O\left(\frac{x^5}{R^4}\right).
$$

因此 Q_theta 在墙壁上近似为常数，而不是严格为常数。小的几何距离误差在 MHz 频率下仍可能对应不可忽略的相位误差。

在名义同心几何下，frontwall 满足 q_g=h_0、z_fw=h_0+s，故：

$$
G(x,z_{\mathrm{fw}})=h_0+\frac{s(x)}2.
$$

新查询坐标则满足：

$$
y_\theta(x,z_{\mathrm{fw}})-G(x,z_{\mathrm{fw}})
=\frac{C_\theta/\cos\theta-h_0}{2}
+\frac{\tan\theta}{2}\left[R\arcsin(x/R)-x\right].
$$

这给出了更明确的条件：中心时间参考应使 C_theta 接近 h_0*cos(theta)，且沿墙壁的高阶项应足够小。满足这些条件时，固定的几何 warp 可以近似替代角度相关 warp。

零角度且采用中心参考时，C_0=h_0，上式两项均为零，因此两种查询坐标在 frontwall 上一致。该一致性并不消除接收波数相关的剩余相位。

存在 misalignment 时，实际管壁不再是名义发射设计的等几何边界；离开 frontwall 后，上述沿墙壁近似也不再直接约束内部像素。不能据此断言原方法在整个液体区域、所有角度下同样准确。

## 11. 非零角度发射距离的一个解析几何声学模型

### 11.1 名义极坐标与模型

令名义设计中心为 (0,-a_0)，定义：

$$
r=\sqrt{x^2+(z+a_0)^2},\qquad
\phi=\operatorname{atan2}(x,z+a_0).
$$

phi 从正 z 方向朝正 x 方向计量。在名义圆弧 r=R 上，希望传播方向相对径向法线的角度为 theta。

取：

$$
b=R\sin\theta,
\qquad L_b(r)=\sqrt{r^2-b^2}+b\arcsin(b/r).
$$

则一个外向传播的几何声学解为：

$$
\boxed{q_{\mathrm{geom},\theta}(r,\phi)=b\phi+L_b(r)-C_{\mathrm{ref}},\qquad r>|b|.}
$$

C_ref 是长度参考常数。它不同于上一节的中心墙壁值 C_theta；在相同时间参考下，后者由 r=R、phi=0 处的 q_theta 决定。

### 11.2 为什么满足恒入射角条件

对该解求导：

$$
\frac{\partial q}{\partial r}=\sqrt{1-\frac{b^2}{r^2}},
\qquad \frac{1}{r}\frac{\partial q}{\partial\phi}=\frac{b}{r}.
$$

因此：

$$
|\nabla q|^2=1-\frac{b^2}{r^2}+\frac{b^2}{r^2}=1.
$$

在 r=R 处，径向分量为 cos(theta)，切向分量为 sin(theta)，恰好对应所要求的恒定入射角。theta=0 时，b=0、L_0(r)=r，退化为径向模型。

它描述的是走时相位，不是完整的有限孔径波场。非零角度时也不是一个固定圆形虚拟源模型。

### 11.3 匹配实际发射时间参考

对阵元 x_e，令：

$$
r_e=\sqrt{x_e^2+a_0^2},\qquad
\phi_e=\operatorname{atan2}(x_e,a_0).
$$

若采用最早发射阵元延时为零的约定，可以取：

$$
C_{\mathrm{ref}}=\min_e\left[b\phi_e+L_b(r_e)\right].
$$

然后比较 q_geom(x_e,0)/c_0 与实际 `TX.Delay/fc`。进入本文成像公式时，还需按第 3.2 节处理有效时间偏差与 t0_offset：

$$
q_\theta=q_{\mathrm{geom},\theta}+c(t_{\mathrm{RefOffset}}-t_{0,\mathrm{offset}}).
$$

该构造直接对应 c_1=c_0 的名义设计条件。如果重建声速改变，实际施加的各阵元延时仍是固定值，不能只替换公式中的声速或角度就宣称精确复现了实际发射波场。

### 11.4 Oslo 仿体采用的是普通虚拟点源 DW

管道恒壁面入射角发射与医学数据中的普通虚拟点源 DW 必须区分。对于 L7_DW_TheGB，令发射参考原点为 r_o，负焦距为 d，发射方向单位向量为 n，则：

$$
\mathbf r_v=\mathbf r_o+d\mathbf n,\qquad
\mathbf n=(\sin\theta,0,\cos\theta)
$$

适用于该数据方位角为零的二维情况。`txOrigin` 是 r_o，不是虚拟源；`focusDistance` 是沿 n 的有符号距离，不是固定的 z 坐标。即使 origin 和焦距不变，theta 改变也会改变源位置。零角度时，该数据源位于探头后方约 20 mm。

阵元位置为 r_e，文件中的实际发射延时为 tau_e。理想点源模型要求：

$$
\tau_e=\frac{\|\mathbf r_e-\mathbf r_v\|-C}{c},
\qquad
C=\operatorname{median}_{e\in\mathcal A}
\left(\|\mathbf r_e-\mathbf r_v\|-c\tau_e\right),
$$

其中 A 表示参与发射的阵元。C 就是代码中的 `referenceDistance`：它将假想点源的传播距离换算到文件的发射时间参考。取中位数只确定公共参考常数，并不重新拟合声速、虚拟源位置或目标位置。还需要检查所有阵元对应的延时残差，不能用公共常数掩盖波前模型失配。

因此像素的发射等效距离是：

$$
q_{\mathrm{Acq},\theta}(x,z)
=\sqrt{(x-x_v)^2+y_v^2+(z-z_v)^2}-C.
$$

若最早参与发射的阵元延时为零，且点源模型精确，则 C=min_e ||r_e-r_v||。这与有限偶数阵元阵列的几何中心到源距离可能有微小差别。

Oslo 脚本按第 3.2 节用 `t0_offset = -initialTime` 修正首样本的时间参考，随后 `qTheta = qAcq`。每次发射分别计算角度、源位置、C 和 initialTime，再在同一物理网格上成像。多角度复合必须先对未逐角度归一化的复数图像求和或平均，再取包络；不能先取绝对值而仍称为相干合成。

## 12. 已检查内容与尚未验证的部分

### 12.1 已检查

- 已核对原版 `f_LayerTMa_BdB1.m` 的角度补偿配套映射、重采样及两步曲率校正。
- 已核对当前两个管道脚本调用 `f_LayerTMa_BdB1_DW.m`，使用 qTheta 构造单次查询深度，不再在该函数内叠加原版两步曲率校正。
- 前次使用 `data/DV14276-C_256_2V_PRF_600_5sec.mat` 的 `P`、`TX`、`Trans` 元数据，对上述解析模型与实际发射延时进行比较。
- 检查采用名义声速 1480 m/s、R=193.675 mm、名义 standoff=20 mm，并分别扣除最小阵元延时；没有通过拟合 frontwall 图像来校准。

| 名义发射角 | 最大延时差 | RMS 延时差 |
|---|---:|---:|
| -20 deg | 40.475 ns | 24.464 ns |
| 0 deg | 21.883 ns | 12.753 ns |
| +20 deg | 40.447 ns | 24.452 ns |

这些是发射边界延时的一致性检查，不是成像定位误差，也不能证明模型精确。偏差来源尚未在此次讨论中分离。

Oslo 仿体的单角度及 25 角度版本已实现并在此前运行中检查：

- 零角度选取第 13 次发射，采用文件声速 1540 m/s；输出范围为 3--50 mm，网格为 1272 x 128。
- 全角度脚本处理 -22.5 至 +22.5 deg 的 25 次发射，并保存各角度复数图像及其相干平均结果。
- 全角度流程中的零角度复数图像与当时的独立零角度结果一致；各角度虚拟源延时模型通过与 TX 元数据的残差检查。
- 同数据、同走时模型的局部 DAS 对照中，约 20 mm 深的中央目标峰值与 TM 相差一个轴向网格间距，约 0.037 mm。这不是独立真值验证。
- 合成图仍有浅层条纹及离轴拖尾；尚未通过受控实验分离剩余相位、有限孔径及数值处理各自的贡献。

以上是已有运行记录，不表示本次文档更新重新运行了这些实验，也不证明大角度近似已经充分准确。

### 12.2 尚未验证

- 尚未用独立真值系统评估非零角度单次 warp 的定位、分辨率和旁瓣误差；实现并出图不等于完成精度验证。
- 尚未确认管道数据每个角度的早期峰 t0_offset 与解析发射距离参考是否足够一致，也未建立通用的独立时间标定值。
- 尚未通过点目标及实际 frontwall 图像评估省略剩余相位后的定位、分辨率和旁瓣变化。
- 以前零角度多参考校正的收敛与耗时结果，不能直接当作本方案非零角度性能的证据。

## 13. 应用于当前代码时的边界

当前单次 warp 方案仅针对第一层图像，处理顺序为：

1. 保留通道数据的线性角度补偿，并校准统一时间参考。
2. 保留倾斜平面波 TM 的 K 映射与重采样。
3. 得到未加曲率校正的复数参考图像 I_TM,theta(x,eta)。
4. 用与发射设置一致的 q_theta 计算 y_theta。
5. 在 (x,y_theta(x,z)) 查询参考图像，输出物理坐标 (x,z) 的图像。
6. 评估剩余相位，不足以满足精度要求时再考虑多参考校正。

原有 `zAdj` 相位校正和 `zMig` warp 被新查询替代，不能重复叠加。查询所需的 eta 范围可能大于最终 z 范围，不能过早裁剪中间图像。

原函数返回的 `D_F_Kx_ps` 仍是其原有传播近似。改善第一层图像的坐标查询，并不自动构造了准确的曲面 frontwall 波场，不能据此宣称第二层传播已经同步得到修正。

## 14. 文献与推导归属

Zhang 等在以下论文中，通过走时 Taylor 匹配，将 DW 成像近似转换为平面波 Fourier 成像加空间坐标变换，并讨论了其计算复杂度：

- M. Zhang et al., *Extension of Fourier-Based Techniques for Ultrafast Imaging in Ultrasound With Diverging Waves*, IEEE TUFFC, 63(12), 2125-2137, 2016. [DOI](https://doi.org/10.1109/TUFFC.2016.2616300)，[作者公开稿](https://www.creatis.insa-lyon.fr/~bernard/publis/uffc_2016_zhang.pdf)。

本文的 y_theta、相位误差分解以及恒入射角解析距离，是针对当前管道几何与代码进行的推导；它们不是上述论文具体公式的直接照搬，也不据此主张方法的新颖性。

## 15. 公式显示说明

本文所有块公式均使用独立行的双美元符号包围，避免将定界符与正文粘连。查看器还需要支持 LaTeX 数学公式渲染；普通纯文本 Markdown 查看器不会自动排版公式。若仍显示原始符号，应检查所用预览器的数学渲染设置。
