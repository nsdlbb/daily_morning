# 3D 光声多物理场脚本快速审阅

## 主要代码问题

1. 脚本整体被完整粘贴了两遍，导致**同一流程重复执行**，会显著增加计算耗时与内存压力。
2. 使用 `scale_xy = 1.5; scale_z = 1.5;` 后，`size(...)*scale` 可能不是整数；建议显式 `round`，避免潜在维度报错。
3. `target_Nz = 320` 时若 `current_Nz > target_Nz`，语句 `skin_model(:, :, 1:current_Nz) = skin_model_base;` 会越界。
4. `p0_optical = p0_optical / max(p0_optical(:));`、`p0_hf = p0_hf / max(...)`、`p0_lf = ...` 若最大值为 0 会产生 NaN/Inf。
5. `sensor_data_hf = gaussianFilter(sensor_data_raw, 1/kgrid.dt, ...)` 参数写错：函数第二参数名为 `dt`，内部又 `Fs = 1/dt`；此处应传 `kgrid.dt`，否则采样率被误写成 `kgrid.dt`。
6. `gaussianFilter` 中 `H = exp(-((abs(f)-fc).^2)/(2*sigma^2))` 是**双边环形带通**，不等价于常见高斯低通/带通设计，需确认是否符合你的物理目标。
7. `interp1(..., 'spline')` 可能产生负值/振铃；虽后续做了截断，但会影响 FWHM 稳定性。

## 主要物理建模风险

1. 光学参数未体现波长依赖（但文案称 NIR 双频/深层穿透），建议明确具体波长并按组织光谱设置 `mua/mus/g/n`。
2. 声学介质 `alpha_coeff/alpha_power` 被设为全局常数，组织差异未体现；深层定量对比时会引入系统偏差。
3. 传感器仅放在 `z=1` 单面，且后续时间反演直接用于 3D 重构，深层会出现有限视角伪影；需要在结论中标注这一限制。
4. `p0_optical(skin_model==1)=0` 直接抹除表皮信号，能提升可视化但不符合真实光声产生机制。
5. 在融合前执行阈值 `p0_hf<0.08`、`p0_lf<0.08` 为经验裁剪，会改变定量关系（SSIM/FWHM 结论仅可作相对比较）。

## 修正优先级建议

- P0：先修复 `gaussianFilter` 的 `dt` 传参错误。
- P1：删除重复脚本块，加入归一化零保护、`target_Nz` 越界保护。
- P2：补充波长参数与组织依赖衰减，重新评估 SSIM/FWHM。
