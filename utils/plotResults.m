function plotResults(signals, cfg, info, varargin)
% PLOTRESULTS 可视化仿真结果
%   signals - 多通道信号 [n_samples x n_mics]
%   cfg     - 仿真配置结构体
%   info    - 信息结构体 (含时延、DOA等)
%   可选: 'save', true 保存图片到 output 目录

    save_fig = false;
    if nargin >= 4 && ~isempty(varargin)
        save_fig = varargin{1};
    end

    fs = cfg.fs;
    n_mics = cfg.n_mics;
    n_samples = size(signals, 1);
    t = (0:n_samples-1)' / fs * 1000;  % 时间轴: ms

    %% 创建大图窗
    figure('Name', '枪声仿真结果 - 五元四棱锥阵', ...
           'Position', [50, 50, 1400, 900], 'Visible', 'on');

    %% ======= 图1: 五通道时域波形 (叠加显示) =======
    subplot(3, 3, [1, 2, 3]);
    plot_colors = {'r', 'g', 'b', 'm', 'k'};
    mic_labels = {'Mic1(X负)', 'Mic2(Y负/近弹道)', 'Mic3(X正)', 'Mic4(Y正)', 'Mic5(中心顶)'};
    offset = 0;
    for i = 1:n_mics
        plot(t, signals(:, i) + offset, plot_colors{i}, 'LineWidth', 1);
        hold on;
        % 标记激波和膛口波到达时刻
        xline(info.delays_shock(i)*1000, '--', 'Color', plot_colors{i});
        xline(info.delays_muzzle(i)*1000, ':', 'Color', plot_colors{i});
        text(t(end)*0.98, offset + 0.1, mic_labels{i}, 'FontSize', 8);
        offset = offset + 2.5;
    end
    xlabel('时间 (ms)'); ylabel('幅度 (各通道垂直偏置)');
    title(sprintf('五通道阵列接收信号 (距离%d m, SNR=%d dB)', ...
          round(info.source_distance), cfg.SNR));
    grid on; hold off;
    % 图例
    legend({'信号', '激波到达', '膛口波到达'}, 'Location', 'best');

    %% ======= 图2: 第一通道频谱 =======
    subplot(3, 3, 4);
    nfft = 2048;
    [Pxx, f] = pwelch(signals(:,1), hann(nfft), nfft/2, nfft, fs);
    plot(f/1000, 10*log10(Pxx), 'b', 'LineWidth', 1);
    xlabel('频率 (kHz)'); ylabel('功率谱 (dB)');
    title('CH1 功率谱密度');
    grid on; xlim([0, fs/2000]);
    % 标出膛口波和激波的频带
    xline(cfg.muzzle_freq_range(1)/1000, '--r', '膛口波');
    xline(cfg.muzzle_freq_range(2)/1000, '--r');
    xline(cfg.shock_freq_range(1)/1000, '--g', '激波');
    xline(cfg.shock_freq_range(2)/1000, '--g');

    %% ======= 图3: 激波区域放大 =======
    subplot(3, 3, [5, 6]);
    % 找到最早激波到达时刻附近
    shock_start = round(min(info.delays_shock) * fs);
    if shock_start < 1, shock_start = 1; end
    % 显示激波附近 ±2ms
    pre_samples = round(0.002 * fs);
    post_samples = round(0.004 * fs);
    win_start = max(shock_start - pre_samples, 1);
    win_end = min(shock_start + post_samples, n_samples);
    window = win_start:win_end;
    if length(window) > 1
        t_zoom = (window-1) / fs * 1000;
        for i = 1:min(n_mics, 3)  % 显示前3个通道
            plot(t_zoom, signals(window, i) + (i-1)*2, plot_colors{i}, 'LineWidth', 1.5);
            hold on;
            text(t_zoom(1), (i-1)*2 + 0.1, mic_labels{i}, 'FontSize', 7, 'Color', plot_colors{i});
        end
        xlabel('时间 (ms)'); ylabel('幅度 (偏置)');
        title('激波(N波)波形放大 (2ms前 ~ 4ms后)');
        grid on; hold off;
    end

    %% ======= 图4: 阵列几何与声源方向 =======
    subplot(3, 3, [7, 8, 9]);
    mic_pos = cfg.mic_positions;
    % 绘制十字形阵列几何
    plot3(mic_pos(:,1)*1000, mic_pos(:,2)*1000, mic_pos(:,3)*1000, ...
          'bo', 'MarkerSize', 10, 'LineWidth', 2);
    hold on;
    % 标记麦克风编号
    for i = 1:n_mics
        text(mic_pos(i,1)*1000, mic_pos(i,2)*1000, mic_pos(i,3)*1000, ...
             sprintf(' M%d', i), 'FontSize', 10, 'FontWeight', 'bold');
    end
    % 绘制十字连线 (X轴: Mic1-Mic3, Y轴: Mic2-Mic4)
    plot3([mic_pos(1,1), mic_pos(3,1)]*1000, ...
          [mic_pos(1,2), mic_pos(3,2)]*1000, ...
          [mic_pos(1,3), mic_pos(3,3)]*1000, 'b-', 'LineWidth', 1.5);
    plot3([mic_pos(2,1), mic_pos(4,1)]*1000, ...
          [mic_pos(2,2), mic_pos(4,2)]*1000, ...
          [mic_pos(2,3), mic_pos(4,3)]*1000, 'b-', 'LineWidth', 1.5);
    % 绘制中心到顶点的连线
    plot3([0, mic_pos(5,1)]*1000, [0, mic_pos(5,2)]*1000, ...
          [0, mic_pos(5,3)]*1000, 'b--', 'LineWidth', 0.5);

    % 标射手方向 (按比例缩放到阵列坐标系旁边)
    dir_vec = [-cfg.array_center(1), -cfg.array_center(2), -cfg.array_center(3)];
    dir_vec = dir_vec / norm(dir_vec) * 20;  % 20mm长度的方向箭头
    quiver3(0, 0, 0, dir_vec(1), dir_vec(2), dir_vec(3), ...
            'r', 'LineWidth', 2, 'MaxHeadSize', 2);
    text(dir_vec(1)*0.5, dir_vec(2)*0.5, dir_vec(3)*0.5, '← 射手方向', 'Color', 'r');

    xlabel('X (mm)'); ylabel('Y (mm)'); zlabel('Z (mm)');
    title(sprintf('五元四棱锥阵几何 (底座30mm, 高20mm)\n射手距离 %.0f m, 方位角 %.1f°, 俯仰角 %.1f°', ...
          info.source_distance, info.theoretical_azimuth, info.theoretical_elevation));
    grid on; axis equal;
    view(45, 20);  % 三维视角
    hold off;

    %% ======= 保存图片 =======
    if save_fig
        if ~exist('output', 'dir'), mkdir('output'); end
        saveas(gcf, fullfile('output', 'simulation_results.png'));
        fprintf('图片已保存到 output/simulation_results.png\n');
    end
end