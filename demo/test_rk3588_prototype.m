%% test_rk3588_prototype.m
% RK3588定位算法原型验证
% 模拟流程: 仿真数据 → 存CSV(模拟采集板) → 读回 → 定位解算 → 对比真值
%
% 移植到RK3588时, 只需将算法部分翻译为C代码

clear; close all; clc;
fprintf('========================================\n');
fprintf('  RK3588 定位算法原型验证\n');
fprintf('  十字五元阵 | 48kHz | FFT互相关\n');
fprintf('========================================\n\n');

%% Step 0: 设置路径
cd(fileparts(fileparts(mfilename('fullpath'))));
addpath('config', 'src', 'utils');

%% Step 1: 生成仿真数据 (模拟真实采集)
fprintf('[Step 1] 生成仿真数据...\n');

cfg = simConfig();
[signals, sim_info] = simulateArray(cfg);

fs = cfg.fs;
array_geom = cfg.mic_positions;
M = cfg.M;
n_samples = size(signals, 1);

% 理论真值
az_true = sim_info.theoretical_azimuth;
el_true = sim_info.theoretical_elevation;
r_true = sim_info.source_distance;

fprintf('  场景: 射手距阵列 %.1fm, 方位 %.1f°, 俯仰 %.1f°\n', ...
        r_true, az_true, el_true);
fprintf('  信号: %d通道, %d采样点, %d Hz\n', cfg.n_mics, n_samples, fs);

%% Step 2: 存为CSV (模拟采集板输出到文件)
fprintf('[Step 2] 保存为CSV (模拟采集板数据输出)...\n');

if ~exist('output', 'dir'), mkdir('output'); end

% 保存为16位整型 (模拟ADC采集)
% 先归一化到[-1,1], 再转到[-32767, 32767]
sig_int = int16(round(signals / max(abs(signals(:))) * 32767));

% 每通道独立CSV (模拟采集板各通道独立输出)
for i = 1:cfg.n_mics
    csvwrite(sprintf('output/rk3588_ch%d.csv', i), double(sig_int(:, i)));
end

% 也保存一个带配置信息的MAT文件 (方便测试)
save('output/rk3588_test_data.mat', 'signals', 'sig_int', 'fs', 'array_geom', 'cfg');

fprintf('  已保存: output/rk3588_ch1.csv ~ ch5.csv (16bit整型)\n');

%% Step 3: 模拟RK3588读取CSV数据
fprintf('[Step 3] 模拟RK3588读取CSV数据...\n');

% 从CSV读回 (在RK3588上这就是从文件/内存读ADC数据)
signals_loaded = zeros(n_samples, cfg.n_mics);
for i = 1:cfg.n_mics
    raw = csvread(sprintf('output/rk3588_ch%d.csv', i));
    % 还原为float (RK3588上ADC读出来就是整型, 转float计算)
    signals_loaded(:, i) = double(raw) / 32767;
end

fprintf('  读回 %d 通道, 每通道 %d 采样点\n', cfg.n_mics, n_samples);

%% Step 4: RK3588定位算法解算
fprintf('[Step 4] RK3588定位算法解算...\n');

tic;
[az_est, el_est, r_est, debug] = rk3588_localize(signals_loaded, fs, array_geom, M);
elapsed = toc;

fprintf('  解算耗时: %.2f ms\n', elapsed * 1000);

%% Step 5: 结果对比
fprintf('[Step 5] 结果对比\n\n');

fprintf('========================================\n');
fprintf('  定位结果 (RK3588算法原型)\n');
fprintf('========================================\n');
fprintf('              真值      估计值     误差\n');
fprintf('  --------|----------|----------|--------\n');
fprintf('  方位角   | %7.1f° | %7.1f° | %6.1f°\n', ...
        az_true, az_est, abs(az_est - az_true));
fprintf('  俯仰角   | %7.1f° | %7.1f° | %6.1f°\n', ...
        el_true, el_est, abs(el_est - el_true));
fprintf('  距离     | %7.1f m | %7.1f m | %6.1f m\n', ...
        r_true, r_est, abs(r_est - r_true));
fprintf('========================================\n\n');

fprintf('中间结果:\n');
fprintf('  TDOA (vs Mic5):\n');
for i = 1:cfg.n_mics
    if i == 5
        fprintf('    Mic%d: 0 μs (参考)\n', i);
    else
        fprintf('    Mic%d: %.3f μs\n', i, debug.tdoa(i)*1e6);
    end
end
fprintf('  Δt (激波-膛口波): %.3f ms\n', debug.delta_t*1000);
fprintf('  方向向量 u = [%.3f, %.3f, %.3f]\n', debug.u(1), debug.u(2), debug.u(3));

%% Step 6: 可视化
fprintf('\n[Step 6] 生成可视化...\n');

figure('Name', 'RK3588定位算法验证', 'Position', [50, 50, 1200, 800]);

% 图1: 原始信号(ADC整型)
subplot(2,3,1);
t = (0:n_samples-1)/fs*1000;
offset = 0;
colors = {'r','g','b','m','k'};
for i = 1:cfg.n_mics
    plot(t, double(sig_int(:,i)) + offset, colors{i}); hold on;
    offset = offset + 40000;
end
xlabel('时间 (ms)'); ylabel('ADC值 (16bit)');
title('模拟ADC采集数据');
grid on;

% 图2: 包络 + 事件检测
subplot(2,3,2);
env = zeros(n_samples,1);
for i = 1:cfg.n_mics
    env = env + conv(abs(signals_loaded(:,i)), ones(round(fs*0.0003),1)/round(fs*0.0003), 'same');
end
env = env / cfg.n_mics;
plot(t, env, 'b'); hold on;
xline(debug.shock_arrival(1)/fs*1000, 'r--', '激波');
xline(debug.muzzle_arrival(1)/fs*1000, 'g--', '膛口波');
xlabel('时间 (ms)'); ylabel('包络');
title('事件检测');
grid on;

% 图3: 方位角对比 (极坐标)
subplot(2,3,3);
polarplot(deg2rad(az_true), r_true, 'ro', 'MarkerSize', 12); hold on;
polarplot(deg2rad(az_est), r_est, 'b*', 'MarkerSize', 12);
legend({'真值', '解算值'}, 'Location', 'southoutside');
title('方位角-距离');

% 图4: 误差柱状图
subplot(2,3,4);
errs = [abs(az_est-az_true), abs(el_est-el_true), abs(r_est-r_true)];
bar(errs, 'FaceColor', [0.3,0.5,0.8]);
set(gca, 'XTickLabel', {'方位角(°)', '俯仰角(°)', '距离(m)'});
ylabel('绝对误差'); title('定位误差'); grid on;

% 图5: TDOA对比
subplot(2,3,5);
d = cfg.mic_positions;
tdoa_true = zeros(cfg.n_mics,1);
for i = 1:4
    dist_i = norm(cfg.array_center + d(i,:) - cfg.shooter_pos);
    dist_5 = norm(cfg.array_center + d(5,:) - cfg.shooter_pos);
    tdoa_true(i) = (dist_5 - dist_i) / cfg.c;  % 声程差/声速
end
tdoa_true(5) = 0;
bar(1:5, tdoa_true*1e6, 'FaceColor', [0.8,0.5,0.3]);
xlabel('麦克风'); ylabel('TDOA (μs)');
legend({'估计值', '理论值'}, 'Location', 'best');
title('TDOA对比'); grid on;

% 图6: 信息摘要
subplot(2,3,6);
axis off;
text(0.1, 0.9, 'RK3588移植要点', 'FontSize', 12, 'FontWeight', 'bold');
text(0.1, 0.75, '1. FFT互相关: arm_rfft_f32()');
text(0.1, 0.65, '2. 包络提取: 整流+滑动平均');
text(0.1, 0.55, '3. DOA矩阵: 预计算伪逆');
text(0.1, 0.45, '4. 数据类型: float32运算');
text(0.1, 0.30, sprintf('FFT点数: %d', 2048));
text(0.1, 0.20, sprintf('互相关窗: ±%d采样', round(fs*0.003)));
text(0.1, 0.10, sprintf('采样率: %d Hz', fs));

saveas(gcf, 'output/rk3588_validation.png');
fprintf('  图片已保存\n');

%% 导出C参考值 (用于RK3588上验证)
fprintf('\n--- 用于RK3588验证的参考值 ---\n');
fprintf('// 理论真值\n');
fprintf('float true_azimuth = %.1f;\n', az_true);
fprintf('float true_elevation = %.1f;\n', el_true);
fprintf('float true_range = %.1f;\n\n', r_true);

fprintf('// 定位结果\n');
fprintf('float estimated_azimuth = %.1f;\n', az_est);
fprintf('float estimated_elevation = %.1f;\n', el_est);
fprintf('float estimated_range = %.1f;\n\n', r_est);

fprintf('// TDOA参考值 (微秒)\n');
for i = 1:5
    fprintf('float tdoa_ch%d = %.3f;  // vs Mic5\n', i, debug.tdoa(i)*1e6);
end
fprintf('\n// 方向向量\n');
fprintf('float dir_vec[3] = {%.6f, %.6f, %.6f};\n', debug.u(1), debug.u(2), debug.u(3));

%% 验证结论
fprintf('\n========================================\n');
if abs(az_est - az_true) < 5 && abs(r_est - r_true) < r_true * 0.3
    fprintf('  算法验证: ✓ 通过\n');
    fprintf('  可移植到RK3588\n');
else
    fprintf('  算法验证: 偏差较大, 需调试\n');
end
fprintf('========================================\n');