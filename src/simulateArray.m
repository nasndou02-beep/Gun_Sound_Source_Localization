function [signals, info] = simulateArray(cfg)
% SIMULATEARRAY 主仿真: 合成五元麦克风阵列接收信号
%   cfg - 仿真配置结构体 (由 simConfig 生成)
% 返回:
%   signals - 多通道信号 [n_samples x n_mics], 各通道独立
%   info    - 包含时延、DOA等信息的结构体
%
% 流程:
%   1. 计算各麦克风时延
%   2. 生成激波 → 各通道按时延放置
%   3. 生成膛口波 → 各通道按时延放置
%   4. 添加噪声

    n_mics = cfg.n_mics;
    n_samples = cfg.n_samples;
    fs = cfg.fs;

    %% 1. 计算各麦克风时延
    [delays_muzzle, delays_shock, miss_distances, shock_amps] = calcTimeDelays(cfg);

    info.delays_muzzle = delays_muzzle;  % [s]
    info.delays_shock = delays_shock;    % [s]
    info.miss_distances = miss_distances;
    info.shock_amps = shock_amps;

    %% 2. 初始化信号矩阵 [n_samples x n_mics]
    signals = zeros(n_samples, n_mics);

    %% 3. 生成膛口波并放置到各通道
    for i = 1:n_mics
        % 计算该麦克风到射手的距离
        mic_global = cfg.array_center + cfg.mic_positions(i, :);
        dist = norm(mic_global - cfg.shooter_pos);

        % 生成膛口波 (传入距离用于幅度衰减)
        muzzle_wave = generateMuzzleBlast(cfg, dist);

        % 按时延放置
        delay_samples = round(delays_muzzle(i) * fs);
        delay_samples = max(delay_samples, 0);

        if delay_samples < n_samples
            n_copy = min(length(muzzle_wave), n_samples - delay_samples);
            signals(delay_samples+1 : delay_samples+n_copy, i) = ...
                signals(delay_samples+1 : delay_samples+n_copy, i) + ...
                muzzle_wave(1:n_copy);
        end
    end

    %% 4. 生成激波并放置到各通道
    for i = 1:n_mics
        % 生成激波 (传入该通道脱靶量)
        shock_wave = generateShockwave(cfg, miss_distances(i));

        % 按激波时延放置
        delay_samples = round(delays_shock(i) * fs);
        delay_samples = max(delay_samples, 0);

        if delay_samples < n_samples
            n_copy = min(length(shock_wave), n_samples - delay_samples);
            signals(delay_samples+1 : delay_samples+n_copy, i) = ...
                signals(delay_samples+1 : delay_samples+n_copy, i) + ...
                shock_wave(1:n_copy);
        end
    end

    %% 5. 添加环境噪声
    signals = addNoise(signals, cfg.SNR);

    %% 6. 计算理论信息 (用于验证定位算法)

    % 阵列中心到射手的水平方位角
    center_to_shooter = cfg.shooter_pos - cfg.array_center;
    info.theoretical_azimuth = atan2d(center_to_shooter(2), center_to_shooter(1));
    % 俯仰角
    horiz_dist = sqrt(center_to_shooter(1)^2 + center_to_shooter(2)^2);
    info.theoretical_elevation = atan2d(center_to_shooter(3), horiz_dist);
    % 斜距
    info.source_distance = norm(center_to_shooter);

    %% 7. 防止削波 (归一化到 [-1, 1])
    max_val = max(abs(signals(:)));
    if max_val > 0
        signals = signals / max_val;
    end

    %% 8. 输出摘要
    info.M = cfg.M;
    info.v_bullet = cfg.v_bullet;
    info.c = cfg.c;
end