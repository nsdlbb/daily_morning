% =========================================================================
% 3D 光声多物理场耦合仿真（改进版）
% 修复项：
% 1) 删除重复流程
% 2) 重采样尺寸整数化与深度维保护
% 3) 归一化零保护
% 4) gaussianFilter 的 dt 传参修复
% 5) 可选表皮信号抑制（默认关闭，保持物理一致性）
% 6) 组织依赖的声学衰减参数
% 7) 阈值改为稳健分位数策略，减少“硬编码阈值”偏差
% =========================================================================
clear; clc; close all;

%% ========================================================================
% 第一阶段：光学仿真
% =========================================================================
disp('>>> 第一阶段：光学仿真（改进版） <<<');
file_id = 1;

% -------------------------- 配置参数 --------------------------
dx = 10e-6; dy = 10e-6; dz = 10e-6;
scale_xy = 1.5; scale_z = 1.5;
target_Nz = 320;
Gamma = 0.12;

% NIR 波长（显式声明，便于后续替换为光谱查表参数）
lambda_nm = 800;
disp(['>> 当前光学参数对应波长: ', num2str(lambda_nm), ' nm']);

% 可选项：是否抑制表皮信号（默认 false，更符合真实 PA 机理）
remove_epidermis_signal = false;

% -------------------------- 读取模型 --------------------------
skin_path = fullfile('Skin', [num2str(file_id), '.mat']);
if ~isfile(skin_path)
    error('未找到模型文件: %s', skin_path);
end

data_skin = load(skin_path);
if ~isfield(data_skin, 'skin')
    error('模型文件缺少变量 ''skin'': %s', skin_path);
end
skin_model_raw = double(data_skin.skin);

% -------------------------- 重采样 --------------------------
disp('>> 重采样到 10um 网格（尺寸整数化）...');
newNx = max(1, round(size(skin_model_raw, 1) * scale_xy));
newNy = max(1, round(size(skin_model_raw, 2) * scale_xy));
newNz = max(1, round(size(skin_model_raw, 3) * scale_z));

[Xq, Yq, Zq] = ndgrid(linspace(1, size(skin_model_raw, 1), newNx), ...
                      linspace(1, size(skin_model_raw, 2), newNy), ...
                      linspace(1, size(skin_model_raw, 3), newNz));
skin_model_base = interp3(skin_model_raw, Yq, Xq, Zq, 'nearest');

% -------------------------- 深度维保护 --------------------------
current_Nx = size(skin_model_base, 1);
current_Ny = size(skin_model_base, 2);
current_Nz = size(skin_model_base, 3);

if current_Nz >= target_Nz
    skin_model = skin_model_base(:, :, 1:target_Nz); % 裁剪
else
    skin_model = zeros(current_Nx, current_Ny, target_Nz);
    skin_model(:, :, 1:current_Nz) = skin_model_base;
    skin_model(:, :, current_Nz + 1:end) = skin_model_base(:, :, end); % 用末层填充
end

[Nx, Ny, Nz] = size(skin_model);

% -------------------------- 植入病灶 --------------------------
disp('>> 植入黑色素瘤病灶...');
tumor_center_x = round(Nx / 2);
tumor_center_y = round(Ny / 2 + 20);
tumor_center_z = 15;
radius_x = 35; radius_y = 30; radius_z = 260;

[X_grid_t, Y_grid_t, Z_grid_t] = ndgrid(1:Nx, 1:Ny, 1:Nz);
tumor_mask = ((X_grid_t - tumor_center_x).^2 / radius_x^2) + ...
             ((Y_grid_t - tumor_center_y).^2 / radius_y^2) + ...
             ((Z_grid_t - tumor_center_z).^2 / radius_z^2) <= 1;
skin_model(tumor_mask & skin_model ~= 4) = 5;

% -------------------------- 光学参数 --------------------------
% [mua(1/mm), mus(1/mm), g, n]
pro_matrix = get_optical_property_matrix(lambda_nm);

% -------------------------- MCX 仿真 --------------------------
disp('>> MCXLAB 宽场平面光源仿真...');
cfg = struct;
cfg.vol = uint8(skin_model);
cfg.unitinmm = dx * 1e3;
cfg.prop = [0, 0, 1, 1; pro_matrix];
cfg.nphoton = 5e7;
cfg.tstart = 0; cfg.tend = 1e-9; cfg.tstep = 1e-9;
cfg.issrcfrom0 = 1;
cfg.autopilot = 1;
cfg.srctype = 'planar';

cfg.srcpos = [1, 1, 1];
cfg.srcparam1 = [Nx, 0, 0, 0];
cfg.srcparam2 = [0, Ny, 0, 0];
cfg.srcdir = [0, 0, 1];

[fluence_top, ~] = mcxlab(cfg);
Fluence = squeeze(fluence_top.data);

if ~isequal(size(Fluence), [Nx, Ny, Nz])
    error('Fluence 尺寸异常：期望 [%d %d %d]，实际 [%s]', Nx, Ny, Nz, num2str(size(Fluence)));
end

% -------------------------- 初始声压 p0 --------------------------
disp('>> 计算初始声压 p0...');
mua_matrix = zeros(Nx, Ny, Nz);
for label_id = 1:5
    mua_matrix(skin_model == label_id) = pro_matrix(label_id, 1);
end

p0_optical = Gamma .* mua_matrix .* Fluence;
if remove_epidermis_signal
    p0_optical(skin_model == 1) = 0;
end
p0_optical = safe_normalize(p0_optical);

% 物理坐标轴（mm）
X_axis = ((0:Nx-1) * dx * 1e3); X_axis = X_axis - mean(X_axis);
Y_axis = ((0:Ny-1) * dy * 1e3); Y_axis = Y_axis - mean(Y_axis);
Z_axis = (0:Nz-1) * dz * 1e3;

% quick check
figure('Position', [100, 300, 520, 450], 'Color', 'w', 'Name', 'P0 Check');
p0_mip_xz = squeeze(max(p0_optical, [], 2));
p0_mip_xz_log = 20 * log10(max(p0_mip_xz, 1e-3));
imagesc(Z_axis, X_axis, p0_mip_xz_log - min(p0_mip_xz_log(:)));
colormap(hot); axis image; colorbar;
title('初始声压 P_0（X-Z 侧视图）'); xlabel('深度 Z (mm)'); ylabel('X (mm)');
drawnow;

%% ========================================================================
% 第二阶段：声学正向 + 双通道时间反演
% =========================================================================
disp('>>> 第二阶段：声学仿真 <<<');
reset(gpuDevice);

kgrid = kWaveGrid(Nx, dx, Ny, dy, Nz, dz);

% 基础声速密度
medium.sound_speed = 1540 * ones(Nx, Ny, Nz);
medium.density = 1000 * ones(Nx, Ny, Nz);
medium.sound_speed(skin_model == 1) = 1720; medium.density(skin_model == 1) = 1190;
medium.sound_speed(skin_model == 2) = 1790; medium.density(skin_model == 2) = 1200;
medium.sound_speed(skin_model == 3) = 1450; medium.density(skin_model == 3) = 971;
medium.sound_speed(skin_model == 4) = 1584; medium.density(skin_model == 4) = 1060;
medium.sound_speed(skin_model == 5) = 1630; medium.density(skin_model == 5) = 1085;

% 组织依赖衰减（相对统一常数更物理）
medium.alpha_coeff = 0.75 * ones(Nx, Ny, Nz); % dB/(MHz^y cm)
medium.alpha_power = 1.5 * ones(Nx, Ny, Nz);
medium.alpha_coeff(skin_model == 1) = 1.2;
medium.alpha_coeff(skin_model == 2) = 1.0;
medium.alpha_coeff(skin_model == 3) = 0.6;
medium.alpha_coeff(skin_model == 4) = 0.2;
medium.alpha_coeff(skin_model == 5) = 1.1;

kgrid.makeTime(medium.sound_speed);
source.p0 = p0_optical;

% 单面稀疏圆盘阵列（有限视角）
sensor.mask = zeros(Nx, Ny, Nz);
disk_radius = 270;
center_x = round(Nx / 2); center_y = round(Ny / 2);
[Xg_sens, Yg_sens] = ndgrid(1:Nx, 1:Ny);
spacing = 3;
grid_mask = (mod(Xg_sens, spacing) == 0) & (mod(Yg_sens, spacing) == 0);
disk_mask = (Xg_sens - center_x).^2 + (Yg_sens - center_y).^2 <= disk_radius^2;
sensor.mask(:, :, 1) = grid_mask & disk_mask;

input_args = {'DataCast', 'gpuArray-single', 'PlotSim', false, 'PMLInside', false, 'PMLSize', 10};

disp('>> 正向传播...');
sensor_data_raw = kspaceFirstOrder3D(kgrid, medium, source, sensor, input_args{:});
sensor_data_raw = gather(sensor_data_raw);

source_tr.p0 = 0;
medium_recon = medium;
sensor_tr.mask = sensor.mask;

% 高频通道
disp('>> 通道 A：40 MHz');
sensor_data_hf = gaussianFilterBandpass(sensor_data_raw, kgrid.dt, 40e6, 80);
sensor_tr.time_reversal_boundary_data = sensor_data_hf;
p0_hf = gather(kspaceFirstOrder3D(kgrid, medium_recon, source_tr, sensor_tr, input_args{:}));

% 低频通道
disp('>> 通道 B：15 MHz');
sensor_data_lf = gaussianFilterBandpass(sensor_data_raw, kgrid.dt, 15e6, 100);
sensor_tr.time_reversal_boundary_data = sensor_data_lf;
p0_lf = gather(kspaceFirstOrder3D(kgrid, medium_recon, source_tr, sensor_tr, input_args{:}));

%% ========================================================================
% 第三阶段：融合与增强
% =========================================================================
disp('>>> 第三阶段：融合与增强 <<<');
[X_grid, Y_grid, Z_grid] = ndgrid(X_axis, Y_axis, Z_axis);

p0_hf = extract_3d_envelope(p0_hf);
p0_lf = extract_3d_envelope(p0_lf);

fov_start_idx = 15;
fov_end_idx = Nz - 40;
if fov_end_idx <= fov_start_idx
    error('FOV 范围非法：fov_start_idx=%d, fov_end_idx=%d', fov_start_idx, fov_end_idx);
end

mask_roi = zeros(Nx, Ny, Nz);
mask_roi(:, :, fov_start_idx:fov_end_idx) = 1;
p0_hf = p0_hf .* mask_roi;
p0_lf = p0_lf .* mask_roi;

p0_hf = safe_normalize(p0_hf);
p0_lf = safe_normalize(p0_lf);

% 稳健阈值：使用 ROI 分位数，替代固定 0.08
hf_thr = quantile(p0_hf(mask_roi > 0), 0.75) * 0.2;
lf_thr = quantile(p0_lf(mask_roi > 0), 0.75) * 0.2;
p0_hf(p0_hf < hf_thr) = 0;
p0_lf(p0_lf < lf_thr) = 0;

z_transition = 0.3;
k_slope = 30;
depth_weight = 1 ./ (1 + exp(k_slope * (Z_grid - z_transition)));
recon_3D = p0_hf .* depth_weight + p0_lf .* (1 - depth_weight);

tgc_alpha = 1.5;
max_gain = 20;
for z_idx = fov_start_idx:fov_end_idx
    gain = min(exp(tgc_alpha * Z_axis(z_idx)), max_gain);
    recon_3D(:, :, z_idx) = recon_3D(:, :, z_idx) * gain;
end
recon_3D_final = robust_log_compress(recon_3D, 35);

%% ========================================================================
% 第四阶段：可视化 + 定量
% =========================================================================
disp('>>> 第四阶段：可视化 + 定量 <<<');

gt_vessels = double(skin_model == 4 | skin_model == 5);
z_roi_start = fov_start_idx;
z_roi_end = fov_end_idx;
z_axis_roi = Z_axis(z_roi_start:z_roi_end);
gt_roi = gt_vessels(:, :, z_roi_start:z_roi_end);
mip_gt_xz = double(squeeze(max(gt_roi, [], 2)));

recon_hf = p0_hf;
recon_lf = p0_lf;
for z_idx = fov_start_idx:fov_end_idx
    gain = min(exp(tgc_alpha * Z_axis(z_idx)), max_gain);
    recon_hf(:, :, z_idx) = recon_hf(:, :, z_idx) * gain;
    recon_lf(:, :, z_idx) = recon_lf(:, :, z_idx) * gain;
end
recon_hf_final = robust_log_compress(recon_hf, 35);
recon_lf_final = robust_log_compress(recon_lf, 35);

mip_hf_xz = double(squeeze(max(recon_hf_final(:, :, z_roi_start:z_roi_end), [], 2)));
mip_lf_xz = double(squeeze(max(recon_lf_final(:, :, z_roi_start:z_roi_end), [], 2)));
mip_fu_xz = double(squeeze(max(recon_3D_final(:, :, z_roi_start:z_roi_end), [], 2)));

ssim_hf = ssim(mip_hf_xz, mip_gt_xz);
ssim_lf = ssim(mip_lf_xz, mip_gt_xz);
ssim_fu = ssim(mip_fu_xz, mip_gt_xz);

figure('Position', [100, 200, 1600, 450], 'Color', 'w', 'Name', 'Ablation Study');
subplot(1, 4, 1); imagesc(z_axis_roi, X_axis, mip_gt_xz); colormap(gray); axis image;
title('A: GT'); xlabel('Z (mm)'); ylabel('X (mm)');
subplot(1, 4, 2); imagesc(z_axis_roi, X_axis, mip_hf_xz); colormap(hot); axis image;
title(sprintf('B: HF 40MHz\nSSIM %.3f', ssim_hf)); xlabel('Z (mm)');
subplot(1, 4, 3); imagesc(z_axis_roi, X_axis, mip_lf_xz); colormap(hot); axis image;
title(sprintf('C: LF 15MHz\nSSIM %.3f', ssim_lf)); xlabel('Z (mm)');
subplot(1, 4, 4); imagesc(z_axis_roi, X_axis, mip_fu_xz); colormap(hot); axis image;
title(sprintf('D: Fusion\nSSIM %.3f', ssim_fu), 'Color', 'r'); xlabel('Z (mm)');
sgtitle('单频 vs 双频融合（有限视角条件下）');

%% ========================================================================
% 第五阶段：FWHM
% =========================================================================
disp('>>> 第五阶段：FWHM 评估 <<<');
figure('Position', [150, 150, 1500, 500], 'Color', 'w', 'Name', 'FWHM Analysis');

vessel_pts = zeros(3, 3);
safe_y_limit = max(1, round(Ny / 2 - 45));
search_region_y = 1:safe_y_limit;
search_base_image = recon_3D_final(:, search_region_y, :);

z_bin_edges = round(linspace(z_roi_start, min(80, z_roi_end), 4));
for i = 1:3
    z_roi = z_bin_edges(i):z_bin_edges(i + 1);
    roi_data = search_base_image(:, :, z_roi);
    [~, max_idx] = max(roi_data(:));
    [vx, vy, vz] = ind2sub(size(roi_data), max_idx);
    vessel_pts(i, :) = [vx, search_region_y(vy), z_roi(vz)];
end

colors = {'#0072BD', '#EDB120', '#D95319'};
labels = {'血管1 浅层', '血管2 中层', '血管3 深层'};

ax_fwhm = subplot(1, 2, 1); hold(ax_fwhm, 'on');
for i = 1:3
    vx = vessel_pts(i, 1); vy = vessel_pts(i, 2); vz = vessel_pts(i, 3);
    vy_range = max(1, vy - 3):min(Ny, vy + 3);
    x_profile_linear = squeeze(mean(recon_3D(:, vy_range, vz), 2));

    if max(x_profile_linear(:)) < 1e-8
        continue;
    end

    x_interp = linspace(min(X_axis), max(X_axis), Nx * 5);
    % 用 pchip 减少 spline 过冲
    x_profile_smooth = interp1(X_axis(:), x_profile_linear(:), x_interp(:), 'pchip', 0);
    x_profile_norm = safe_normalize(max(x_profile_smooth, 0));

    [~, center_loc] = max(x_profile_norm);
    relative_x = x_interp(:) - x_interp(center_loc);
    plot(ax_fwhm, relative_x, x_profile_norm, 'Color', colors{i}, 'LineWidth', 2.0, 'DisplayName', labels{i});

    half_max = 0.5;
    [~, center_idx] = max(x_profile_norm);
    left_idx = center_idx;
    while left_idx > 1 && x_profile_norm(left_idx) >= half_max
        left_idx = left_idx - 1;
    end
    right_idx = center_idx;
    while right_idx < length(x_profile_norm) && x_profile_norm(right_idx) >= half_max
        right_idx = right_idx + 1;
    end

    left_x = relative_x(left_idx);
    right_x = relative_x(right_idx);
    fwhm_val = right_x - left_x;

    plot(ax_fwhm, [left_x, right_x], [half_max, half_max], '|-', 'Color', colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
    text(ax_fwhm, right_x + 0.01, half_max + i * 0.03 - 0.03, sprintf('%.0f um', fwhm_val * 1e3), ...
        'Color', colors{i}, 'FontSize', 11, 'FontWeight', 'bold');
end

grid(ax_fwhm, 'on'); box(ax_fwhm, 'on');
xlabel(ax_fwhm, '横向扩散距离 (mm)'); ylabel(ax_fwhm, '归一化 PSF');
title(ax_fwhm, '多深度 FWHM 对比（线性包络）');
xlim(ax_fwhm, [-0.25, 0.35]); legend(ax_fwhm, 'Location', 'northeast');

recon_mip_xy = squeeze(max(recon_3D_final(:, :, z_roi_start:z_roi_end), [], 3));
ax_map = subplot(1, 2, 2);
imagesc(ax_map, Y_axis, X_axis, recon_mip_xy); colormap(ax_map, hot); axis(ax_map, 'image'); hold(ax_map, 'on');
for i = 1:3
    vx = vessel_pts(i, 1); vy = vessel_pts(i, 2); vz = vessel_pts(i, 3);
    plot(ax_map, [Y_axis(vy) - 0.1, Y_axis(vy) + 0.1], [X_axis(vx), X_axis(vx)], '-', 'Color', colors{i}, 'LineWidth', 1.5);
    plot(ax_map, Y_axis(vy), X_axis(vx), 'x', 'Color', colors{i}, 'MarkerSize', 8, 'LineWidth', 2);
    text(ax_map, Y_axis(vy) - 0.35, X_axis(vx) - 0.05, sprintf('点%d (Z=%.2fmm)', i, Z_axis(vz)), ...
        'Color', colors{i}, 'FontSize', 10, 'FontWeight', 'bold');
end
xlabel(ax_map, 'Y (mm)'); ylabel(ax_map, 'X (mm)'); title(ax_map, 'ROI 定位图');

disp('>>> 全流程结束：改进版仿真执行完成 <<<');

% =========================================================================
% 辅助函数
% =========================================================================
function pro_matrix = get_optical_property_matrix(lambda_nm)
    % 示例参数：此处给出 NIR 附近的一组“可运行”参数。
    % 若用于严格定量研究，请替换为实验标定或文献拟合数据。
    switch lambda_nm
        case 800
            pro_matrix = [ ...
                0.20, 15.0, 0.90, 1.40; ... % 1 epidermis
                0.02, 12.0, 0.90, 1.40; ... % 2 dermis
                0.01, 10.0, 0.90, 1.40; ... % 3 fat
                0.50, 10.0, 0.90, 1.35; ... % 4 vessel
                0.40, 10.0, 0.90, 1.42  ... % 5 tumor
            ];
        otherwise
            warning('未配置 %d nm 的参数，回退到 800 nm。', lambda_nm);
            pro_matrix = [ ...
                0.20, 15.0, 0.90, 1.40; ...
                0.02, 12.0, 0.90, 1.40; ...
                0.01, 10.0, 0.90, 1.40; ...
                0.50, 10.0, 0.90, 1.35; ...
                0.40, 10.0, 0.90, 1.42  ...
            ];
    end
end

function filtered_data = gaussianFilterBandpass(data, dt, fc, bw_percent)
    % 沿时间维（第2维）执行高斯带通。
    Fs = 1 / dt;
    Nt = size(data, 2);

    if mod(Nt, 2) == 0
        f = (-Nt/2:Nt/2-1) * (Fs / Nt);
    else
        f = (-(Nt-1)/2:(Nt-1)/2) * (Fs / Nt);
    end

    bw = fc * (bw_percent / 100);
    sigma = bw / (2 * sqrt(2 * log(2))); % 由 FWHM 转 sigma

    % 对称双峰：+fc 与 -fc
    H_pos = exp(-((f - fc).^2) / (2 * sigma^2));
    H_neg = exp(-((f + fc).^2) / (2 * sigma^2));
    H = (H_pos + H_neg);
    H = H / max(H(:));
    H = reshape(H, 1, []);

    data_fft = fftshift(fft(data, [], 2), 2);
    data_fft_filtered = data_fft .* H;
    filtered_data = real(ifft(ifftshift(data_fft_filtered, 2), [], 2));
end

function env_3d = extract_3d_envelope(data_3d)
    data_perm = permute(data_3d, [3, 1, 2]);
    env_perm = abs(hilbert(data_perm));
    env_3d = permute(env_perm, [2, 3, 1]);
end

function img_out = robust_log_compress(img, dr)
    img = safe_normalize(img);
    img_log = 20 * log10(img + 1e-6);
    img_log = img_log - max(img_log(:));
    img_log(img_log < -dr) = -dr;
    img_out = (img_log + dr) / dr;
end

function out = safe_normalize(in)
    max_val = max(in(:));
    if max_val > 0
        out = in ./ max_val;
    else
        out = zeros(size(in), 'like', in);
    end
end
