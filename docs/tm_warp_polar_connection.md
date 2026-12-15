# f_LayerTMa_BdB1 的 TM + warp 与极坐标传播的近似联系

分析日期：2026-09-25。对象：项目根目录 `f_LayerTMa_BdB1.m`，零角度、第一层、均匀液体。

## 结论与前提

存在可明确推导的近似联系：当前代码可以解释为“平面波 TM + 以 frontwall 为参考的、近竖直接收条件下的 DW/PW 等效深度校正”。它不是完整极坐标传播方程的离散实现。

以下推导是对当前算子的数学解释，不能据此声称这是原作者设计该代码时使用的推导。假定时间零点已经正确统一，虚拟源模型有效，先取名义对准情况。只追踪传播相位与坐标映射，忽略振幅权重、有限孔径、频谱插值和深度截断造成的误差。

`Copy_of_DV_das_quick_est_clean/f_LayerTMa_BdB1.m` 的对应步骤受第三个参数 `warp` 控制；本文讨论的是根目录中始终执行这两步的版本。

## 1. 符号和几何

定义：

- $c=c_1=c_B$：液体声速。
- $R$：管道内半径。
- $h=\mathrm{layer1}$，$a=\mathrm{zOffset}=R-h$。
- $s(x)=\mathrm{zAdj}(x)=\sqrt{R^2-x^2}-R\leq0$。
- $z_w(x)=h+s(x)$：frontwall 的 Cartesian 深度。
- $q(x,z)=\sqrt{(z+a)^2+x^2}-a$：相对于半径 $a$ 的径向距离。

理想零角度虚拟源为 $(0,-a)$，发射走时为 $q/c$。在 frontwall 上，$q=h$，所以 $q-z_w=-s$。

本笔记的 $k=\omega/c$、$k_x$、$K$ 使用 rad/m。原代码 `Kx`、`Kz` 使用 cycles/m，两者相差 $2\pi$。

## 2. TM 的原始成像相位

零角度时，代码第 53 行相当于

$$
K=k+\gamma,\qquad \gamma=\sqrt{k^2-k_x^2}.
$$

其中 $k$ 对应平面波发射，$\gamma$ 对应接收波的轴向波数。以 $y$ 表示尚未校正的 TM 图像深度，其谱合成相位为

$$
k_xx+Ky=k_xx+(k+\gamma)y.
$$

相位符号采用与 MATLAB `fft`/`ifft` 对应的重建约定；若对全部频谱取共轭，符号相应整体翻转，不改变以下等效坐标和残差绝对值。

## 3. 第一个校正的实际深度平移是 s/2

代码先执行

```matlab
v = cB/2;
Fnew = v*Kz;
D_Kz_Kx(:,j) = interp1(Fnew(:,j),D_F_Kx(:,j),F(:,j),'spline',0);
```

插值之后，输出轴上的 `F` 数值应记作 $\nu$；它与原始数据的物理频率 $f$ 不再具有逐行对应关系。根据 `dz=c*dt/2`，新轴的物理轴向波数为

$$
K=\frac{2\pi\nu}{v}=\frac{4\pi\nu}{c}.
$$

第 78 行的校正因此是

$$
\exp\left(i2\pi\nu\frac{s(x)}c\right)
=\exp\left(iK\frac{s(x)}2\right).
$$

记未校正图像为 $I_{\rm TM}(x,y)$。按逆 Fourier 变换的平移性质：

$$
I_1(x,u)=I_{\rm TM}\left(x,u+\frac{s(x)}2\right).
$$

即图像中的一个峰值由 $y_p$ 移到 $u_p=y_p-s/2$。由于 $s\leq0$，峰值向更深处移动。这里不能把它解释为物理深度移动了 $s$，也不能把已经重采样后的 $\nu$ 直接当成输入物理频率 $f$。

## 4. 第二个 warp 是什么坐标映射

第 92-93 行是

```matlab
zMig = sqrt((z_axis + zOffset).^2 - (x_axis(ix) + xErr).^2) - zOffset;
IQdata(:,ix) = interp1(zMig,IQdata(:,ix),z_axis,'spline',0);
```

先令 $xErr=0$，以 $u$ 表示代码中用于构造 `zMig` 的原轴。这一步把原样本 $I_1(x,u)$ 放到新的坐标

$$
z=\sqrt{(u+a)^2-x^2}-a.
$$

因此，在最终物理坐标 $(x,z)$ 处取值时，实际查询的是反映射

$$
u=\sqrt{(z+a)^2+x^2}-a=q(x,z).
$$

合并两步校正，得到当前代码的连续理想化算子：

$$
\boxed{I_{\rm code}(x,z)=I_{\rm TM}(x,G(x,z)),\qquad
G(x,z)=q(x,z)+\frac{s(x)}2.}
$$

原实现的有限深度范围和 `interp1(...,0)` 会把查询范围外的值置零；上式在有效插值区间内成立。它是一个深度映射，横向坐标仍然为 $x$，没有把接收阵列变成圆弧，也没有做角向 FFT。

## 5. 从实际 DW 相位推导等效 TM 深度

在均匀介质的平面接收角谱中，一个位于 $(x,z)$ 的目标有发射相位 $kq$，接收轴向相位 $\gamma z$。除去共同的横向项，其成像补偿相位应为

$$
\Phi_{\rm DW}=kq+\gamma z.
$$

如果希望用平面波 TM 在深度 $y_*$ 处的相位替代它，应要求

$$
(k+\gamma)y_*=kq+\gamma z,
$$

即

$$
y_*=\frac{kq+\gamma z}{k+\gamma}
=z+\frac{q-z}{1+\cos\beta},\qquad
\gamma=k\cos\beta.
$$

$\beta$ 是接收平面波分量相对于 Cartesian 深度轴的角度，不是发射 steering angle，也不是相对于径向的极坐标接收角。

注意 $y_*$ 依赖 $k_x/k$，所以一般不存在一个与频谱无关的深度 warp 能精确替代所有接收方向。

当接收主要近竖直，即 $|k_x|/k\ll1$ 时，$\gamma\approx k$，于是

$$
\boxed{y_*\approx\frac{q+z}{2}.}
$$

这也可以从走时直接得到：近竖直接收时，往返时间近似 $(q+z)/c$；用平面波脉冲回波深度标尺解释，就是 $(q+z)/2$。

在 frontwall 上，$z=h+s$、$q=h$，因此

$$
\frac{q+z}{2}=h+\frac s2=q+\frac s2=G.
$$

这给出了当前代码两个 correction 的联合解释：前壁处近竖直接收的 TM 深度先是 $h+s/2$；频域平移将其移到径向坐标 $h$；圆弧 warp 再把它放回真实深度 $h+s$。

## 6. 可以明确写出的遗漏相位

定义 $\delta=q-z$。当前代码的相位为 $(k+\gamma)G$，相对于 DW 所需相位的残差为

$$
\begin{aligned}
\Delta\Phi
&=(k+\gamma)\left(q+\frac s2\right)-(kq+\gamma z)\\
&=\gamma(\delta+s)+\frac{s}{2}(k-\gamma).
\end{aligned}
$$

这两个项有不同来源：

1. $\gamma(\delta+s)$：用固定 frontwall 曲率校正代替不同深度的实际几何。前壁上该项为零，离开前壁后一般不为零。
2. $s(k-\gamma)/2$：近竖直接收近似遗漏的角度相关相位。它在前壁上也仍然存在。

特别地，在 frontwall 上：

$$
\boxed{\Delta\Phi_{\rm wall}
=\frac{ks}{2}(1-\cos\beta)
\approx\frac{ks\beta^2}{4}.}
$$

小角度条件只是几何近似；为了保持相干聚焦，还必须要求这个残差相对于 1 rad 足够小。不能只看 $h/R$ 很小就断言整个孔径都准确。

在 $R=193.675$ mm、$c=1470$ m/s、$f=4$ MHz 时，自行代入上式得到：

| 前壁横向位置 | 接收角 | 相位残差绝对值 |
| --- | --- | --- |
| 20 mm | 10 deg | 0.134 rad |
| 20 mm | 20 deg | 0.534 rad |
| 20 mm | 30 deg | 1.186 rad |
| 38.25 mm | 10 deg | 0.495 rad |
| 38.25 mm | 20 deg | 1.967 rad |
| 38.25 mm | 30 deg | 4.369 rad |

这些是单个接收角谱分量的残差，并非实测图像误差。实际影响取决于目标散射和有效孔径。连续光滑管壁的主要镜面回波与点缺陷的角谱分布不同，所以 wall 看起来合理不能证明全部缺陷都准确聚焦。

## 7. 与此前极坐标 WKB 推导的联系和边界

此前共同圆弧 $r_0$ 上的数据对应径向相位

$$
\Phi_m=k(r-r_0)+\int_{r_0}^r\sqrt{k^2-m^2/\rho^2}\,d\rho.
$$

在整个径向区间满足 $|m|/(k\rho)\ll1$ 时，展开到二阶：

$$
\begin{aligned}
\Phi_m
&\approx2k(r-r_0)-\frac{m^2}{2k}\left(\frac1{r_0}-\frac1r\right)\\
&=\left(2k-\frac{m^2}{2kr_0r}\right)(r-r_0).
\end{aligned}
$$

当整个传播区间都很薄，即 $|r-r_0|/r_c\ll1$ 且两个端点都靠近 $r_c$ 时，把 $r_0r$ 近似为固定的 $r_c^2$，并在局部切平面取 $k_x\approx m/r_c$，则

$$
\Phi_m\approx\left(2k-\frac{k_x^2}{2k}\right)(r-r_0).
$$

而平面波 TM 有

$$
k+\sqrt{k^2-k_x^2}\approx2k-\frac{k_x^2}{2k}.
$$

所以极坐标 WKB 和 TM 在局部切平面、薄径向带、近轴条件下共享同一个二阶色散核。这解释了为什么 TM 可以成为一种快速近似的传播内核。

但局部切向 $k_x$ 与代码中全局 Cartesian `Kx` 还需要坐标和参考面变换，不能直接全局等同。上述展开本身也不会自动产生代码中精确的 `s/2` 和 `zMig` 两行。要得到这两行，还必须引入前几节的等效走时及 frontwall 参考几何近似。

因此，两种方法在主导相位近似上有联系，不能把当前代码称为完整 polar migration，也不能把它的图像 warp 当作真实接收波场的 redatuming。

## 8. 与已发表坐标校正方法的联系

Zhang et al. (2016) 使用 DW/PW 收发走时的一阶 Taylor 匹配建立坐标变换，然后用平面波 Fourier 重建加坐标校正。对居中虚拟源，其变换可写成

$$
d=\sqrt{x^2+z^2},\qquad
b=\frac{q+d}{z+d},\qquad (x_p,z_p)=(bx,bz).
$$

在近轴 $|x|\ll z$ 条件下，$d\approx z$，所以

$$
z_p\approx\frac{q+z}{2},\qquad
x_p-x=\frac{x(q-z)}{z+d}.
$$

进一步忽略较小的横向位移，并限于 frontwall 附近，即得到与当前代码 $G=q+s/2$ 相同的主导深度校正。这是不同近似方法在特定极限下的联系，不表示当前代码逐项等价于该论文；尤其不能在 $|x|\ll z$ 不成立的整个宽孔径浅层 ROI 中直接套用这个结论。

参考：

- Zhang et al., *Extension of Fourier-Based Techniques for Ultrafast Imaging in Ultrasound With Diverging Waves*, IEEE TUFFC, 2016, DOI: 10.1109/TUFFC.2016.2616300. [作者公开全文](https://www.creatis.insa-lyon.fr/~bernard/publis/uffc_2016_zhang.pdf)，Section II-B，Eqs. (5)-(8)。
- Ali and Dahl, *Angular spectrum method for curvilinear arrays: Theory and application to Fourier beamforming*, JASA Express Letters, 2022, DOI: 10.1121/10.0010536. [论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC9119002/)、[作者实现](https://github.com/rehmanali1994/CurvilinearAngularSpectrumMethod)。对应圆弧参考面的极坐标传播；不是本文对当前代码解释的直接来源。

## 9. 偏移、第二输出和验证

对于当前代码的非零 `xErr`，几何恒等式中用 $X=x+xErr$ 替换 $x$，并保留 $a=R-\mathrm{layer1}$，仍可以准确描述代码执行的 warp。但要把 $q/c$ 解释为实际发射走时，还必须确认实际虚拟源与这套几何一致。按名义位置设计的固定 TX delays 不会因为传入偏移值就自动改变，实际偏移/声速失配要另行分析。

最后的 `D_F_Kx_ps = D_F_Kx.*exp(1i*2*pi*layer*Kz)` 使用的是未经过图像 warp 的频谱分支。本文得到的 $I_{\rm code}$ 等效深度，不意味着第二输出已经变成圆弧上的真实接收波场。

为核对符号、半因子和 `interp1` 方向，实际运行了根目录原函数：零角度、单一正频率、`Kx=0` 合成频谱。采用 $c=1470$ m/s、$dt=25$ ns、`NtFFT=4096`、`Nx=32`、`NxFFT=64`、`dx=2.4 mm`、$R=193.675$ mm、$h=20$ mm；测试频率为 1.953125 MHz。

在有效深度 8-27 mm 内，原函数输出与解析表达式

$$
\exp\left[i\frac{4\pi f}{c}\left(q+\frac s2\right)\right]
$$

的相对 RMS 差为 $1.4089\times10^{-5}$，最大绝对差为 $2.3618\times10^{-5}$。若故意将相位平移符号改为 $q-s/2$，相对 RMS 差为 1.4633。另对不同位置/角度核对残差恒等式，数值误差在 $10^{-12}$ rad 以内。

这些检查确认的是对代码算子的数学解释，不是对实际 DW 成像精度的实验验证。本次未修改 MATLAB 实现，未运行实际 RF 数据成像。
