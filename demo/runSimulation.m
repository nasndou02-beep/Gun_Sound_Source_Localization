%% runSimulation.m
% 枪声仿真系统 - 一键运行演示
% 模拟步枪射击: 膛口波 + 激波 → 五元四棱锥麦克风阵列
%
% 使用方法:
%   1. 在 MATLAB 中打开此文件所在目录
%   2. 在命令行输入:  runSimulation
%   3. 或在编辑器中直接点击"运行"
%
% 输出:
%   - 五通道仿真信号
%   - 时域/频谱/阵列几何可视化
%   - 数据导出到 output/ 目录

%% 清理环境
clear; close all; clc;
fprintf('========================================\n');
fprintf('  枪声仿真系统 v1.0\n');
fprintf('  十字形五元阵 | 48kHz | 膛口波+激波\n');
fprintf('========================================\n\n');

%% 切换到项目根目录并添加路径
cd(fileparts(fileparts(mfilename('fullpath'))));
addpath('config', 'src', 'utils');
fprintf('[1/5] 路径已添加 (config, src, utils)\n');

%% 1. 加载配置
fprintf('[2/5] 加载仿真配置...\n');
cfg = simConfig();

%% 2. 运行主仿真
fprintf('[3/5] 运行阵列仿真...\n');
tic;
[signals, info] = simulateArray(cfg);
elapsed = toc;

%% 3. 显示结果摘要
fprintf('[4/5] 仿真完成 (耗时 %.2f s)\n\n', elapsed);
fprintf('--- 仿真结果摘要 ---\n');
fprintf('阵列布局:  五元四棱锥 (底座30mm×30mm, 中心高20mm)\n');
fprintf('采样率:    %d Hz\n', cfg.fs);
fprintf('子弹速度:  %.1f m/s (M=%.2f)\n', cfg.v_bullet, cfg.M);
fprintf('射手距离:  %.1f m\n', info.source_distance);
fprintf('方位角:    %.1f°\n', info.theoretical_azimuth);
fprintf('俯仰角:    %.1f°\n', info.theoretical_elevation);
fprintf('信号长度:  %.1f ms (%d 采样点)\n', ...
        cfg.n_samples/cfg.fs*1000, cfg.n_samples);
fprintf('SNR:       %d dB\n\n', cfg.SNR);

fprintf('--- 各通道时延 ---\n');
fprintf('  通道  | 激波时延(ms) | 膛口波时延(ms) | 时延差(ms) | 脱靶量(m)\n');
fprintf('  -------|-------------|---------------|-----------|----------\n');
for i = 1:cfg.n_mics
    fprintf('  Mic%d  |   %6.3f     |    %6.3f      |  %6.3f   |  %5.2f\n', ...
        i, info.delays_shock(i)*1000, info.delays_muzzle(i)*1000, ...
        (info.delays_muzzle(i)-info.delays_shock(i))*1000, ...
        info.miss_distances(i));
end
fprintf('\n');

%% 4. 可视化
fprintf('[5/5] 生成可视化图表...\n');
plotResults(signals, cfg, info, true);

%% 5. 导出数据
exportData(signals, cfg, 'gunshot_sim');

fprintf('========================================\n');
fprintf('  仿真完成! 关闭图表窗口可退出\n');
fprintf('========================================\n');