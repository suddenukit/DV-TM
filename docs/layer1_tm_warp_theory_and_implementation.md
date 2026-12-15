# Layer-1 Divergent-Wave TM Migration: Warp Theory and Implementation

Date: 2026-11-06.

This document explains the phase model supporting the revised layer-1 warp, its relationship to the original curvature corrections, and the associated MATLAB changes. It also records the time-reference issue identified in a zero-angle comparison.

The document distinguishes exact algebra within an assumed model from imaging approximations and experimental observations. No MATLAB implementation is changed by this document.

## 1. Scope and Main Result

The target is imaging the homogeneous liquid layer and the pipe front wall using a linear receive array and a prescribed divergent-wave (DW) transmission. The method retains the existing tilted-plane-wave Temme-Mueller (TM) migration kernel and replaces the two original image curvature corrections with one transmit-model-dependent coordinate query.

The proposed approximation is:

$$
I_{\mathrm{DW},\theta}(x,z)
\approx I_{\mathrm{TM},\theta}\bigl(x,y_\theta(x,z)\bigr),
$$

$$
\boxed{
y_\theta(x,z)=\frac{1}{2}
\left[z+\frac{q_\theta(x,z)-x\sin\theta}{\cos\theta}\right].
}
$$

Here q_theta is an effective transmit travel-time distance, not an angle. Its additive constant must match the time reference of the preprocessed RF data.

The formula applies to zero and nonzero reference angles, provided that the transmit model is appropriate and the omitted residual phase is sufficiently small. It is not an exact transformation of arbitrary DW imaging into plane-wave imaging.

This document does not derive steel-layer refraction, mode conversion, multiple reflections, or an amplitude-correct elastic-wave inversion. See the separate [layer-2 analysis](tm_layer2_curved_interface_analysis.md) for that distinction.

## 2. Files and Version Status

Relevant files inspected for this document:

| File | Role |
|---|---|
| [f_LayerTMa_BdB1.m](../f_LayerTMa_BdB1.m) | Current layer-1 TM kernel and single qTheta-dependent warp |
| [Copy_of_f_LayerTMa_BdB1.m](../Copy_of_f_LayerTMa_BdB1.m) | Retained source of the original two curvature corrections |
| [script_DW_TMa_LdL_misalignment.m](../script_DW_TMa_LdL_misalignment.m) | Zero-angle liquid imaging, followed by longitudinal steel imaging |
| [script_DW_TMa_TdT_misalignment.m](../script_DW_TMa_TdT_misalignment.m) | Nonzero-angle liquid imaging, followed by transverse steel imaging |
| [diagnose_layer1_wall_position.m](../diagnose_layer1_wall_position.m) | Controlled zero-angle comparison of warp and time-reference choices |

The current acquisition scripts use:

```matlab
params.qTheta = qAcq - c1*tauCenter;
```

An earlier version instead used `qAcq - c1*t0_offset`. The distinction is important: these expressions assume different relationships between the model time origin and the RF recording time origin. The earlier version is discussed as a diagnostic case, not as the current recommended formula.

## 3. Coordinates, Geometry, and Notation

### 3.1 Probe coordinates versus pipe coordinates

All output pixels remain in the probe-centred Cartesian coordinate system. A receive element is at (x_r,0), and a physical image point is at (x,z), with positive z directed toward the wall.

| Symbol | Meaning | Code correspondence |
|---|---|---|
| R | Nominal pipe inner radius | `pipe_IR` |
| h0 | Nominal standoff used in transmit design | `standoff` |
| a0=R-h0 | Axial offset of the nominal design centre | `a` in qTheta construction |
| e | Lateral misalignment | `xErr` |
| z_err | Axial misalignment | `zErr` |
| h=h0+z_err | Actual wall-height parameter | `layer1` |
| ag=R-h | Actual pipe-centre axial offset | `zOffset` in layer 1 |
| c | Liquid sound speed used for reconstruction | `c1`, or `cB` inside the function |
| theta | Liquid reference transmission angle | `params.theta0` in layer 1 |

The nominal transmit-design centre and actual pipe centre are, respectively:

$$
C_0=(0,-a_0),\qquad C_g=(-e,-a_g).
$$

The actual front-wall geometry is:

$$
z_{\mathrm{fw}}(x)=\sqrt{R^2-(x+e)^2}-a_g,
$$

$$
s(x)=z_{\mathrm{fw}}(x)-h
=\sqrt{R^2-(x+e)^2}-R.
$$

The quantity s(x) is the original `zAdj`.

The transmit model uses polar coordinates relative to C0:

$$
r_0=\sqrt{x^2+(z+a_0)^2},\qquad
\phi_0=\operatorname{atan2}(x,z+a_0).
$$

Using z+a0 does not change the global origin. It computes the displacement from C0 to a point already expressed in probe coordinates.

### 3.2 Spectral variables

The mathematical derivation uses angular frequencies and wavenumbers:

$$
\omega=2\pi f,\qquad k=\omega/c.
$$

| Symbol | Meaning | Units |
|---|---|---|
| p | Receive lateral wavenumber before angle compensation | rad/m |
| kappa | Lateral spectral coordinate after angle compensation | rad/m |
| gamma | Receive axial wavenumber | rad/m |
| K | Combined transmit-receive axial wavenumber used by TM | rad/m |
| eta | Intermediate TM image depth coordinate | m |
| y_theta | Intermediate depth queried for a physical output pixel | m |

The code uses `F` in Hz and `Kx`, `Kz` in cycles/m, so:

$$
\kappa=2\pi\,\texttt{Kx},\qquad
K=2\pi\,\texttt{Kz}.
$$

We use negative-exponent forward Fourier transforms and positive-exponent inverse transforms. Only propagating receive components are considered in the phase derivation.

## 4. Define the Transmit Distance with Its Time Reference

Let T_TX,acq be the modeled transmit travel time measured from the acquisition transmit reference. Define:

$$
q_{\mathrm{Acq},\theta}(x,z)=cT_{\mathrm{TX,acq},\theta}(x,z).
$$

Represent the raw echo arrival time as:

$$
T_{\mathrm{RF}}=T_{\mathrm{TX,acq},\theta}+T_{\mathrm{RX}}+t_{\mathrm{System}}.
$$

The parameter tSystem is the common offset between the modeled transmit reference and the RF recording/pulse reference. It can include acquisition timing and effective pulse/group-delay conventions. It is not a geometric travel time. A single scalar tSystem is itself an approximation if the instrumental delay is channel- or frequency-dependent.

Multiplying the RF spectrum by exp(i omega t0) advances it by t0. Consequently, the transmit distance used in the imaging phase must be:

$$
\boxed{
q_\theta=q_{\mathrm{Acq},\theta}
+c(t_{\mathrm{System}}-t_{0,\theta}).
}
$$

The constant in q_theta is therefore physically significant. Subtracting t0 from both the data time and the corresponding model time is not inherently double compensation; the error occurs when their original references do not match.

## 5. Why Angle Compensation Precedes TM

Before lateral Fourier transformation, the script applies:

```matlab
tShiftMig = x_axis*sin(theta)/c1 + t0_offset;
D_F_x = D_F_x .* exp(1i*2*pi*F0(:)*tShiftMig(:).');
```

Consider the angle term separately:

$$
D_c(x_r,\omega)=D(x_r,\omega)e^{ikx_r\sin\theta}.
$$

The Fourier shift property gives:

$$
\widehat D_c(\kappa,\omega)
=\widehat D(\kappa-k\sin\theta,\omega),
\qquad
\boxed{p=\kappa-k\sin\theta.}
$$

For a point scatterer at (x,z), the receive angular-spectrum phase contributes p x + gamma z, where:

$$
\gamma=\sqrt{k^2-p^2}.
$$

Adding the effective transmit phase k q_theta and changing the lateral spectral variable gives:

$$
px+kq_\theta+\gamma z
=\kappa x+k(q_\theta-x\sin\theta)+\gamma z.
$$

Define:

$$
Q_\theta=q_\theta-x\sin\theta.
$$

Apart from the common lateral term kappa x, the phase to match is therefore:

$$
\boxed{\Phi_\theta=kQ_\theta+\gamma z.}
$$

The angle compensation is an efficient change of spectral reference. It does not actually turn a curved wavefront into a plane wave. Its placement before TM is consistent with the existing migration kernel; removing it while leaving that kernel unchanged would use the wrong receive wavenumber.

## 6. The Reference TM Mapping

For a reference plane wave with the same angle and matched time origin:

$$
q_{\mathrm{PW},\theta}=x\sin\theta+z\cos\theta.
$$

Its compensated axial phase is:

$$
\Phi_{\mathrm{PW},\theta}
=\left[k\cos\theta+\gamma\right]z.
$$

Thus the TM mapping is:

$$
\boxed{
K=k\cos\theta+
\sqrt{k^2-(\kappa-k\sin\theta)^2}.
}
$$

This is already implemented in the original kernel:

```matlab
S = 1 - (cB*Kx./F - sin(theta)).^2;
Kz = (F/cB).*(sqrt(S) + cos(theta));
Fnew = (cB/2)*Kz;
```

The actual code masks nonpropagating components and handles invalid square-root entries before interpolation.

### 6.1 Why interpolation is from Fnew to F

Each input spectral sample at a physical frequency f has a mapped axial-frequency label:

$$
\nu(f,\kappa)=\frac{c}{2}\frac{K(f,\kappa)}{2\pi}.
$$

These labels are generally nonuniform. For each lateral spectral column, the code assigns them to the input samples and resamples onto a uniform output nu grid:

```matlab
D_Kz_Kx(:,j) = interp1(Fnew(:,j),D_F_Kx(:,j), ...
                      F(:,j),'spline',0);
```

On the output side, the numerical `F` grid now represents the artificial coordinate nu, not the original physical frequency of each sample. The resulting axial spatial frequency is 2 nu/c in cycles/m. Consequently, the IFFT depth spacing is:

$$
\Delta\eta=c\Delta t/2.
$$

This explains `etaAxis = (0:NtFFT-1).' * (cB*params.dt/2)`.

For a fully amplitude-consistent migration, the variable transformation and propagation model also require the appropriate Jacobian and amplitude weights. The revised implementation retains the original interpolation amplitudes and primarily modifies the phase/position model.

## 7. Derive the DW Warp and the Omitted Phase

Define:

$$
y_\theta=\frac12\left(z+\frac{Q_\theta}{\cos\theta}\right),
\qquad
\delta_\theta=\frac{Q_\theta}{\cos\theta}-z.
$$

Then:

$$
Q_\theta=\cos\theta\left(y_\theta+\frac{\delta_\theta}{2}\right),
\qquad
z=y_\theta-\frac{\delta_\theta}{2}.
$$

Substituting into the actual axial phase yields:

$$
\begin{aligned}
\Phi_\theta
&=k\cos\theta\left(y_\theta+\frac{\delta_\theta}{2}\right)
+\gamma\left(y_\theta-\frac{\delta_\theta}{2}\right)\\
&=K y_\theta+
\frac{\delta_\theta}{2}(k\cos\theta-\gamma).
\end{aligned}
$$

Therefore:

$$
\boxed{
\Phi_\theta=K y_\theta+\Delta\Phi_{\mathrm{res}},
\qquad
\Delta\Phi_{\mathrm{res}}
=\frac{\delta_\theta}{2}(k\cos\theta-\gamma).
}
$$

This decomposition is an algebraic identity within the chosen transmit travel-time and receive angular-spectrum model. It does not require a small-angle expansion.

The implemented approximation is to omit DeltaPhi_res. Its adequacy depends on the effective frequency and receive-angle support, not only on the nominal transmit angle:

$$
\left|\frac{\delta_\theta}{2}(k\cos\theta-\gamma)\right|\ll 1
$$

is a sufficient local phase-error condition. A finite-aperture transmit field with multiple arrivals may also violate the underlying single-travel-time model.

### 7.1 Zero-angle specialization

For theta=0:

$$
y_0=\frac{q_0+z}{2},\qquad
\delta_0=q_0-z,\qquad
K=k+\gamma.
$$

Since (k-gamma)(k+gamma)=kappa squared:

$$
\boxed{
\Phi_0=Ky_0+\delta_0\frac{\kappa^2}{2K}.
}
$$

The zero-angle residual is not automatically zero. It vanishes for the axial receive component and grows with lateral receive wavenumber.

### 7.2 Nonzero angles

For nonzero theta:

$$
k\cos\theta-\gamma
=\frac{\kappa^2-2\kappa k\sin\theta}{K}.
$$

Thus the zero-angle residual filter cannot simply be reused unchanged for nonzero angles. The current single-warp implementation omits the general residual term; it does not implement a nonzero-angle residual correction.

## 8. Why One IFFT Followed by Interpolation Is Sufficient for the Approximation

Let S_theta be the TM-resampled spectrum. Form the intermediate image:

$$
I_{\mathrm{TM},\theta}(x,\eta)
=\iint S_\theta(\kappa,K)
e^{i(\kappa x+K\eta)}\,d\kappa\,dK.
$$

After omitting the residual phase, evaluate this same integral at eta=y_theta(x,z):

$$
I_{\mathrm{DW},\theta}(x,z)
\approx I_{\mathrm{TM},\theta}\left(x,y_\theta(x,z)\right).
$$

The IFFT does not make eta equal to physical z. Instead, for each physical output pixel, the algorithm reads the complex intermediate image at the corresponding query depth and stores that value at the physical pixel.

The current code implements this directly:

```matlab
etaAxis = (0:NtFFT-1).' * (cB*params.dt/2);
[X,Z] = meshgrid(x_axis(:).',z_axis(:));
QTheta = params.qTheta - X*sin(theta);
yQuery = (Z + QTheta/cos(theta))/2;

IQdata = complex(zeros(size(Z)));
for ix = 1:Nx
    IQdata(:,ix) = interp1(etaAxis,IQ_TM(:,ix), ...
                          yQuery(:,ix),'spline',0);
end
```

Complex IQ values are interpolated before envelope detection. Keeping the full intermediate depth axis avoids premature cropping when a valid physical output pixel queries a different intermediate depth. Queries outside the available intermediate support still return zero.

With fixed interpolation order, the extra geometry and warp cost is O(N_img). The FFT and TM interpolation remain the dominant operations, so the method retains the asymptotic cost of one TM reconstruction per angle. This is a complexity statement, not a measured speedup claim.

## 9. Construct qAcq for the Nominal Constant-Incidence DW

### 9.1 The nominal centre is not always a virtual point source

Use the nominal circular geometry, not the estimated actual pipe centre:

$$
b=R\sin\theta,\qquad
q_{\mathrm{raw}}(r_0,\phi_0)=b\phi_0+L_b(r_0).
$$

The required radial function follows from the homogeneous eikonal equation:

$$
|\nabla q|^2
=\left(\frac{dL_b}{dr}\right)^2+\frac{b^2}{r^2}=1.
$$

Choosing the outward radial branch:

$$
\frac{dL_b}{dr}=\sqrt{1-b^2/r^2},
\qquad
\boxed{L_b(r)=\sqrt{r^2-b^2}+b\arcsin(b/r).}
$$

At r=R, the tangential component of the propagation direction is b/R=sin(theta), giving the specified constant incidence angle relative to the nominal wall normal. The branch requires r>|b| and should not be used near a radial turning point without further analysis.

For theta=0, b=0 and L0(r)=r. The nominal centre can then be interpreted as a virtual point source.

For nonzero theta, the ray lines have a distance |b| from that centre; they are tangent to a concentric circle of radius |b|. They generally do not share a common virtual point source. Thus changing the steering angle does not mean simply moving a single point source and retaining the same interpretation.

If the actual transmit delays instead implement a displaced point source, its appropriate model is a point-source distance with a matched reference constant. The present analytic model must be checked against the actual `TX.Delay`; the name "divergent wave" alone does not establish which model applies.

### 9.2 Match the acquisition delay reference

For element locations (x_e,0), define:

$$
C_{\mathrm{ref},\theta}
=\min_e\left[
b\operatorname{atan2}(x_e,a_0)
+L_b\left(\sqrt{x_e^2+a_0^2}\right)\right].
$$

Then:

$$
q_{\mathrm{Acq},\theta}
=b\phi_0+L_b(r_0)-C_{\mathrm{ref},\theta}.
$$

This matches the convention that the minimum modeled element transmit delay is zero. If the actual transmit sequence uses a different common delay, that difference must also be accounted for. The minimum actual delay was zero in the zero-angle diagnostic described below.

The scripts construct the model as follows:

```matlab
th = params.theta0;              % Scalar liquid reference angle
a = pipe_IR - standoff;          % Nominal design-centre offset
b = pipe_IR*sin(th);
L = @(r) sqrt(r.^2-b^2) + b*asin(b./r);

[X,Z] = meshgrid(params.x_axis(:).',params.z_axis(:));
r = hypot(X,Z+a);
phi = atan2(X,Z+a);
xe = params.x_axis(:).';
re = hypot(xe,a);
Cref = min(b*atan2(xe,a) + L(re));
qAcq = b*phi + L(r) - Cref;
```

The current scripts set c1 equal to the acquisition design sound speed. If c1 is swept independently, changing only theta through a Snell-like reference-angle formula does not establish that this analytic field remains consistent with the fixed transmit delays.

### 9.3 Positive and negative angles

The sign of b must be retained. L_b(r) is even in b, whereas b phi changes sign. For a symmetric array and matched time references, the ideal model has the mirror relation:

$$
q_{\mathrm{Acq},-\theta}(x,z)
=q_{\mathrm{Acq},\theta}(-x,z).
$$

In the TdT script, the angle index within the selected-angle list is `ia`, while the acquisition angle index is `aInd(ia)`. The associated RF data, actual transmit delays, and scalar liquid angle must refer to the same transmission.

This qTheta is still a liquid-layer model. Do not replace its liquid angle with the refracted transverse angle in steel.

## 10. Where xErr and zErr Enter

The incident wavefield is set by the acquired transmit sequence. Moving the pipe does not move the nominal transmit-design centre in the probe frame.

Therefore, at a fixed physical point (x,z) in homogeneous liquid, the model qAcq should not be changed merely because the estimated pipe position changes. The misalignment changes where the interface intersects that field:

$$
q_{\mathrm{Acq,fw}}(x)
=q_{\mathrm{Acq}}\bigl(x,z_{\mathrm{fw}}(x)\bigr).
$$

For zero angle, explicitly:

$$
q_{\mathrm{Acq,fw}}(x)
=\sqrt{x^2+
\left[\sqrt{R^2-(x+e)^2}+z_{\mathrm{err}}\right]^2}
-C_{\mathrm{ref}}.
$$

Both misalignment parameters are present when evaluating the fixed field on the actual wall. They should not also be inserted into r0 as though the transmit-design centre had moved.

In the current scripts, zErr additionally affects the chosen output-depth extent through `layer1`. Changing that extent is not itself a transmit phase correction.

## 11. Relationship to the Original Two Curvature Corrections

### 11.1 Original post-TM phase screen

After TM resampling and lateral IFFT, the old function applied:

```matlab
D_Kz_x(:,ix) = D_Kz_x(:,ix) .* ...
    exp(1i*2*pi*zAdj(ix)*F(:,1)/cB);
```

At this stage F represents nu, and K=4 pi nu/c. Hence the multiplier is exp(i K s/2), producing the intermediate-depth shift:

$$
I_{\mathrm{shift}}(x,\eta)
=I_{\mathrm{TM}}(x,\eta+s(x)/2).
$$

It is a half-sag shift in the intermediate depth coordinate. It must not be interpreted using F as the original physical frequency.

### 11.2 Original axial relabelling

The old code then used:

```matlab
zMig = sqrt((z_axis+zOffset).^2-(x_axis(ix)+xErr).^2)-zOffset;
IQdata(:,ix) = interp1(zMig,IQdata(:,ix),z_axis,'spline',0);
```

It labels an intermediate sample eta as:

$$
z_{\mathrm{label}}
=\sqrt{(\eta+a_g)^2-(x+e)^2}-a_g.
$$

On a valid monotone branch, the inverse query is:

$$
q_g(x,z)=\sqrt{(z+a_g)^2+(x+e)^2}-a_g.
$$

Combining the two original operations gives the continuous query map:

$$
\boxed{G(x,z)=q_g(x,z)+s(x)/2.}
$$

The discrete implementation additionally incurs interpolation and finite-support effects.

### 11.3 Why the old warp can work well at the front wall

On the actual circular front wall, q_g=h and z_fw=h+s. Therefore:

$$
G(x,z_{\mathrm{fw}})=h+s/2
=\frac{h+z_{\mathrm{fw}}}{2}.
$$

For an ideal concentric zero-angle transmission with centre-referenced timing, q0=h along that wall. The new half-sum warp then gives exactly the same wall query:

$$
y_0(x,z_{\mathrm{fw}})=\frac{q_0+z_{\mathrm{fw}}}{2}
=G(x,z_{\mathrm{fw}}).
$$

This explains the close relationship of the two methods near a matched front wall. It does not make them equivalent away from the wall, under misalignment, or for arbitrary nonzero-angle transmit fields.

More generally, their phase discrepancy can be separated as:

$$
\Phi_\theta-KG
=K(y_\theta-G)+\Delta\Phi_{\mathrm{res}}.
$$

The first term is a difference in the coordinate query; the second is a receive-wavenumber-dependent phase that neither a simple half-sum warp nor a geometric wall fit generally removes.

The revised warp replaces the old two corrections. They should not be stacked without a new derivation, since that would generally compensate overlapping geometry twice.

## 12. Time Referencing in the Current Scripts

### 12.1 Three distinct quantities

| Quantity | Meaning |
|---|---|
| `TXdelays(:,angle)` | Programmed relative element firing times |
| `t0_offset` | Data-derived early-peak time used to advance the RF data |
| `tSystem` | Common offset between modeled transmit timing and RF/pulse timing |

The scripts obtain `TXdelays` from `TX(ia).Delay/fc`. These relative delays determine the transmit wavefront but do not, by themselves, determine the absolute RF time reference.

The current peak estimator uses the two central receive channels. If those peaks track the corresponding central-element firing events, one may approximate:

$$
t_{0,\theta}\approx t_{\mathrm{System}}+\tau_{\mathrm{center},\theta}.
$$

Combining this with the general effective-distance definition gives:

$$
\boxed{q_\theta\approx q_{\mathrm{Acq},\theta}-c\tau_{\mathrm{center},\theta}.}
$$

This is the basis of the current `qAcq - c1*tauCenter` expression. It is conditional on the early peak identifying the intended event; acoustic cross-talk, ringing, a wall echo, or a different pulse fiducial can invalidate the estimate.

### 12.2 What is currently implemented

The zero-angle LdL script currently uses:

```matlab
tauCenter = mean(TXdelays([Nx/2 Nx/2+1],2));
params.qTheta = qAcq - c1*tauCenter;
```

The hard-coded column 2 assumes that the zero-angle acquisition is the second transmission. A general implementation should retain the actual selected zero-angle index; it should not rely on a loop variable that has subsequently been overwritten.

The TdT script currently uses the selected acquisition index:

```matlab
tauCenter = mean(TXdelays([Nx/2 Nx/2+1],aInd(ia)));
params.qTheta = qAcq - c1*tauCenter;
```

Both scripts still estimate `t0_offset` from the measured early peaks and use that value in RF preprocessing. They have not been changed here to use a separately calibrated common tSystem.

### 12.3 A calibrated alternative

If a stable common tSystem has been independently established, a consistent alternative is:

```matlab
tauCenter = mean(TXdelays([Nx/2 Nx/2+1],angleIndex));
t0_offset = tauCenter + tSystem;
params.qTheta = qAcq - c1*tauCenter;
```

This avoids repeated peak selection, but its calibration must not be replaced by per-image tuning to force agreement with an assumed wall position.

### 12.4 Sample-index convention

The script time axis begins at sample index 1 corresponding to time zero. The current estimator is:

```matlab
t0_offset = dt*(leftPeak+rightPeak)/2;
```

Under that time-axis convention, the corresponding sample time is:

```matlab
t0_offset = dt*((leftPeak+rightPeak)/2 - 1);
```

The existing expression is one sample later. Correcting this affects the estimated offset and requires consistent treatment of any tSystem calibration. The diagnostic results below deliberately used the existing expression to reproduce the script, not an independently corrected time convention.

## 13. Implementation Change Summary

| Part | Original implementation | Revised implementation / reason |
|---|---|---|
| RF angle compensation | Linear angle phase and common time advance | Retained; defines the lateral spectral reference |
| TM spectral mapping | Tilted-plane-wave K mapping and spline interpolation | Retained; provides the reference migration |
| Transmit model | Implicit in geometric curvature corrections | Explicit `qTheta` array for each physical pixel and angle |
| Post-TM sag screen | Multiplied by exp(i K s/2) | Removed from the revised image path |
| Output warp | Actual-pipe radial relabelling | Query at y_theta derived from the transmit phase model |
| Intermediate depth support | Cropped to Nz before output warp | Full FFT depth retained before querying |
| Time reference | Encoded implicitly by preprocessing and corrections | Must be explicit in qTheta; current scripts use central-delay referencing |
| Second-layer spectrum | `D_F_Kx.*exp(1i*2*pi*layer*Kz)` | Unchanged |

Some original parameters, including `zAdj`, `xErr`, and `zOffset`, are still read by the current layer-1 function even though its revised image-warp block no longer uses them directly.

The returned `D_F_Kx_ps` does not contain the new qTheta image warp. Therefore, improving the first-layer image does not automatically correct the curved-interface wavefield supplied to layer 2. The unchanged return spectrum remains a plane-reference propagation result.

## 14. Zero-Angle Wall-Position Diagnostic

The diagnostic used `DV14276-C_256_2V_PRF_600_5sec.mat`, frame 192, zero-angle transmission, c=1480 m/s, and identical TM spectral data for all three output mappings. It used zErr=2.04 mm and xErr=-0.23 mm for the comparison geometry.

No additional frequency-band or receive-angle restriction was introduced beyond the kernel's existing propagating-wave mask. The output depth was extended consistently across methods to avoid clipping a shifted wall peak.

For each lateral column, the strongest envelope sample within 1.5 mm of the supplied frontDist curve was selected. The table reports mean absolute peak-position error over |x|<35 mm relative to that curve, not an independently measured ground-truth surface.

| Reconstruction | Mean absolute wall-peak error |
|---|---:|
| Original two curvature corrections | 0.0749 mm |
| New warp with qTheta=qAcq-c*t0_offset | 0.2156 mm |
| New warp with qTheta=qAcq, equivalent to tSystem=t0_offset | 0.0701 mm |

For this diagnostic:

$$
t_{0,\mathrm{offset}}=0.384\ \mu\mathrm{s},\qquad
ct_{0,\mathrm{offset}}/2=0.28416\ \mathrm{mm}.
$$

The time-reference change explains the approximately 0.28 mm movement between the two new-warp images. It supports a timing-reference explanation for this particular loss of wall alignment; it does not independently establish that the true hardware delay is exactly 0.384 microseconds.

The modeled zero-angle element-delay shape differed from the actual normalized TX delays by at most 21.883 ns. This is a delay-shape consistency check, not a complete validation of the acoustic transmit field.

The original script output ended at approximately 21.975 mm, while the supplied wall geometry reached approximately 22.040 mm. This output-support limitation can obscure the central wall independently of the migration model.

Artifacts:

- [Comparison figure](../output/layer1_wall_diagnostic/comparison.png)
- [Saved comparison arrays](../output/layer1_wall_diagnostic/comparison.mat)
- [Reproducible diagnostic script](../diagnose_layer1_wall_position.m)

The diagnostic was performed before the subsequent central-delay edits now present in the acquisition scripts. It explicitly reconstructs its three stated timing cases and does not automatically follow future script changes.

## 15. What Has and Has Not Been Established

Established within the stated model:

- The tilted-plane-wave TM phase mapping and the DW phase decomposition are algebraically consistent.
- The single warp follows by omitting a specified residual phase, rather than by assuming that an IFFT depth is automatically physical depth.
- The original two corrections have a clear continuous query map and agree with the half-sum model on an ideal, time-matched, concentric zero-angle wall.
- A controlled zero-angle data comparison identified a substantial time-reference contribution to the observed wall-position shift.

Not established by these results:

- Exact DW imaging for arbitrary transmit fields, apertures, or steering angles.
- Accuracy of the neglected residual phase over the full measured angular spectrum.
- A universal or independently calibrated tSystem value.
- Robust nonzero-angle performance across acquisitions, or accuracy during sound-speed sweeps.
- Amplitude-correct inversion or correct curved-interface propagation into layer 2.

Useful checks before interpreting an apparent improvement are: consistent angle/data indexing; TX delay-shape agreement; common timing conventions; sufficient output and intermediate depth support; and comparison of wall position and point-spread behaviour before angle compounding.

The derivations in this document are project-specific analytical arguments supported by the inspected code and the stated diagnostic. They should not be presented as independent experimental validation or as a published proof of the full acquisition model.
