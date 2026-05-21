%% testLocalization.m
% 定位算法测试: 仿真枪声 → 定位解算 → 对比真值
% 验证: 方位角、俯仰角、距离的估计精度

clear; close all; clc;
fprintf('========================================\n');
fprintf('  枪声定位算法测试\n');
fprintf('  十字五元阵 | 48kHz | 膛口波+激波\n');
fprintf('========================================\n\n');

%% 切换到项目根目录并添加路径
cd(fileparts(fileparts(mfilename('fullpath'))));
addpath('config', 'src', 'utils');

%% 1. 加载配置
cfg = simConfig();
t = (0:cfg.n_samples-1)' / cfg.fs * 1000;  % 时间轴 (ms)
fprintf('[1/5] 仿真参数已加载\n');

%% 2. 运行仿真
fprintf('[2/5] 生成仿真信号...\n');
[signals, sim_info] = simulateArray(cfg);

%% 3. 定位解算
fprintf('[3/5] 运行定位算法...\n');
[az_est, el_est, range_est, loc_info] = localizeGunshot(signals, cfg);

%% 4. 对比真值
fprintf('[4/5] 对比定位结果...\n\n');

% 真实值
az_true = sim_info.theoretical_azimuth;
el_true = sim_info.theoretical_elevation;
range_true = sim_info.source_distance;

fprintf('========================================\n');
fprintf('  定位结果对比\n');
fprintf('========================================\n');
fprintf('              真值      估计值     误差\n');
fprintf('  --------|----------|----------|--------\n');
fprintf('  方位角   | %6.1f°  | %6.1f°  | %6.1f°\n', ...
        az_true, az_est, abs(az_est - az_true));
fprintf('  俯仰角   | %6.1f°  | %6.1f°  | %6.1f°\n', ...
        el_true, el_est, abs(el_est - el_true));
fprintf('  距离     | %6.1f m | %6.1f m | %6.1f m\n', ...
        range_true, range_est, abs(range_est - range_true));
fprintf('========================================\n\n');

fprintf('详细中间结果:\n');
fprintf('  激波-膛口波时延差 Δt = %.3f ms\n', loc_info.delta_t * 1000);
fprintf('  α (阵列-射手与弹道夹角) = %.1f°\n', loc_info.alpha);
fprintf('  马赫数 M = %.2f\n', cfg.M);
fprintf('  方向向量 u = [%.3f, %.3f, %.3f]\n', loc_info.direction_vector);
fprintf('\n');

%% 5. 可视化
fprintf('[5/5] 生成可视化图表...\n');

figure('Name', '定位算法测试', 'Position', [50, 50, 1200, 800]);

% 图1: 原始5通道信号 + 标记检测结果
subplot(2, 2, 1);
plot_colors = {'r', 'g', 'b', 'm', 'k'};
offset = 0;
for i = 1:cfg.n_mics
    plot(t, signals(:, i) + offset, plot_colors{i}, 'LineWidth', 1);
    hold on;
    % 标记检测到的激波和膛口波
    xline(loc_info.shock_arrival_samples(i)/cfg.fs*1000, ...
          '--', 'Color', plot_colors{i});
    xline(loc_info.muzzle_arrival_samples(i)/cfg.fs*1000, ...
          ':', 'Color', plot_colors{i});
    offset = offset + 2;
end
xlabel('时间 (ms)'); ylabel('幅度');
title('五通道信号 + 事件检测 (虚线=激波, 点线=膛口波)');
grid on; hold off;

% 图2: 定位误差
subplot(2, 2, 2);
metrics = {'方位角(°)', '俯仰角(°)', '距离(m)'};
errors = [abs(az_est - az_true), abs(el_est - el_true), abs(range_est - range_true)];
true_vals = [az_true, el_true, range_true];
bar(errors, 'FaceColor', [0.8, 0.3, 0.3]);
set(gca, 'XTickLabel', metrics);
ylabel('绝对误差');
title('定位误差');
grid on;
for i = 1:3
    text(i, errors(i), sprintf('%.1f', errors(i)), ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end

% 图3: 极坐标方位角对比
subplot(2, 2, 3);
polarplot(deg2rad(az_true), range_true, 'ro', 'MarkerSize', 12, 'LineWidth', 2);
hold on;
polarplot(deg2rad(az_est), range_est, 'b*', 'MarkerSize', 12, 'LineWidth', 2);
legend({'真值', '估计值'}, 'Location', 'southoutside');
title('方位角-距离极坐标图');

% 图4: 信息摘要
subplot(2, 2, 4);
axis off;
text(0.1, 0.9, '定位算法中间参数', 'FontSize', 14, 'FontWeight', 'bold');
text(0.1, 0.75, sprintf('参考麦克风: Mic5 (中心)'));
text(0.1, 0.65, sprintf('TDOA估计方法: 互相关'));
text(0.1, 0.55, sprintf('DOA解算方法: 最小二乘'));
text(0.1, 0.40, sprintf('膛口波TDOA (μs):'));
for i = 1:cfg.n_mics
    if i == 5
        text(0.1, 0.32 - (i-1)*0.07, sprintf('  Mic%d: 0 (参考)', i));
    else
        text(0.1, 0.32 - (i-1)*0.07, ...
             sprintf('  Mic%d: %.1f μs', i, loc_info.tdoa_muzzle(i)*1e6));
    end
end
text(0.1, 0.05, sprintf('Δt = %.2f ms', loc_info.delta_t*1000));

%% 保存图片
saveas(gcf, fullfile('output', 'localization_result.png'));
fprintf('图片已保存到 output/localization_result.png\n');

fprintf('\n========================================\n');
if abs(az_est - az_true) < 5 && abs(range_est - range_true) < range_true * 0.3
    fprintf('  定位算法测试: ✓ 通过\n');
else
    fprintf('  定位算法测试: 偏差较大, 需调整参数\n');
end
fprintf('========================================\n');