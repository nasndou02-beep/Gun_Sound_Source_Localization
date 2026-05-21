function [azimuth, elevation, range_est, info] = localizeGunshot(signals, cfg)
% LOCALIZEGUNSHOT 枪声定位算法 (基于互相关时延估计 + 最小二乘测向 + Δt测距)
%   signals - 5通道信号 [n_samples x 5]
%   cfg     - 仿真配置结构体
% 返回:
%   azimuth    - 方位角估计值 (度), 正X为0°, 逆时针为正
%   elevation  - 俯仰角估计值 (度), 水平为0°
%   range_est  - 距离估计值 (m)
%   info       - 详细信息结构体

    fs = cfg.fs;
    n_mics = cfg.n_mics;
    n_samples = size(signals, 1);

    %% 1. 事件检测: 找激波和膛口波到达时刻
    % 用原始信号包络 + 短时能量检测
    sig_env = zeros(n_samples, 1);
    for i = 1:n_mics
        env = abs(hilbert(signals(:, i)));
        sig_env = sig_env + env;
    end
    sig_env = sig_env / n_mics;

    % 平滑
    win_len = round(fs * 0.0003);
    sig_env = conv(sig_env, ones(win_len,1)/win_len, 'same');

    % 自适应阈值
    threshold = mean(sig_env) + 2 * std(sig_env);

    % 找到所有超过阈值的段落
    above = sig_env > threshold;
    % 找上升沿
    rising = diff([0; above]);
    peak_starts = find(rising > 0);

    % 至少找到2个事件 (激波 + 膛口波)
    shock_arrival = zeros(n_mics, 1);
    muzzle_arrival = zeros(n_mics, 1);

    % 全信号包络检测主要事件
    if length(peak_starts) >= 2
        % 第一个显著事件 = 激波
        shock_global = peak_starts(1);
        % 第二个显著事件 = 膛口波
        muzzle_global = peak_starts(2);
    elseif length(peak_starts) == 1
        shock_global = peak_starts(1);
        muzzle_global = round(n_samples * 0.5);
    else
        shock_global = round(n_samples * 0.05);
        muzzle_global = round(n_samples * 0.5);
    end

    % 在激波附近找各通道精确到达
    for i = 1:n_mics
        env_i = abs(hilbert(signals(:, i)));
        env_i = conv(env_i, ones(win_len,1)/win_len, 'same');

        % 激波: 在 shock_global 附近找第一个峰值
        search_win = max(shock_global - round(fs*0.001), 1) : ...
                     min(shock_global + round(fs*0.003), n_samples);
        if length(search_win) > 2
            [~, loc] = max(env_i(search_win));
            shock_arrival(i) = search_win(1) + loc - 1;
        else
            shock_arrival(i) = shock_global;
        end

        % 膛口波: 在 muzzle_global 附近找第一个峰值
        search_win = max(muzzle_global - round(fs*0.002), 1) : ...
                     min(muzzle_global + round(fs*0.005), n_samples);
        if length(search_win) > 2
            [~, loc] = max(env_i(search_win));
            muzzle_arrival(i) = search_win(1) + loc - 1;
        else
            muzzle_arrival(i) = muzzle_global;
        end
    end

    % 激波-膛口波时延差
    delta_t = mean(muzzle_arrival - shock_arrival) / fs;

    info.shock_arrival_samples = shock_arrival;
    info.muzzle_arrival_samples = muzzle_arrival;
    info.delta_t = delta_t;

    %% 2. TDOA精估计: 互相关 (以Mic5为参考)
    ref_mic = 5;
    tdoa_muzzle = zeros(n_mics, 1);

    % 用膛口波事件附近的信号做互相关
    t_mid = round(mean(muzzle_arrival));
    corr_win = max(t_mid - round(fs*0.003), 1) : ...
               min(t_mid + round(fs*0.003), n_samples);

    for i = 1:n_mics
        if i == ref_mic
            tdoa_muzzle(i) = 0;
            continue;
        end

        x = signals(corr_win, i);
        y = signals(corr_win, ref_mic);

        [corr, lags] = xcorr(x, y, 'normalized');
        [~, max_idx] = max(abs(corr));
        lag_samples = lags(max_idx);

        % ★ 关键修复: xcorr中lag负值表示x领先y → TDOA为正 (早到)
        % tau = t_ref - t_i 表示通道i相对参考的提前量
        tau_i = -lag_samples / fs;
        tdoa_muzzle(i) = tau_i;
    end

    info.tdoa_muzzle = tdoa_muzzle;

    %% 3. DOA解算: 最小二乘法
    % 关系: (r_i - r_ref) · u = c * τ_i
    % 其中 τ_i = t_ref - t_i > 0 表示通道i比参考早到

    mic_pos = cfg.mic_positions;
    r_ref = mic_pos(ref_mic, :);

    A = zeros(n_mics-1, 3);
    b = zeros(n_mics-1, 1);
    c = cfg.c;

    idx = 0;
    for i = 1:n_mics
        if i == ref_mic, continue; end
        idx = idx + 1;
        A(idx, :) = (mic_pos(i, :) - r_ref);
        b(idx) = c * tdoa_muzzle(i);
    end

    % 最小二乘解: u = (A^T A)^{-1} A^T b
    u = (A' * A) \ (A' * b);

    % 单位化
    u_norm = norm(u);
    if u_norm > 0
        u = u / u_norm;
    end

    % 方位角: atan2(u_y, u_x) (正X为0°, 逆时针为正)
    azimuth = atan2d(u(2), u(1));

    % 俯仰角: atan2(u_z, sqrt(u_x^2 + u_y^2))
    elevation = atan2d(u(3), sqrt(u(1)^2 + u(2)^2));

    info.direction_vector = u;

    %% 4. 测距: 利用激波-膛口波时延差
    % Δt = R/c - R*cos(α)/v - R*sin(α)/c
    % R = Δt * c / (1 - sin(α) - cos(α)/M)
    %
    % α = 阵列-射手方向(u) 与 弹道方向 的夹角

    d_traj = cfg.trajectory_dir(:)' / norm(cfg.trajectory_dir);
    u_shooter = u(:)';

    cos_alpha = abs(dot(u_shooter, d_traj));
    sin_alpha = sqrt(max(0, 1 - cos_alpha^2));
    alpha = acosd(cos_alpha);
    info.alpha = alpha;

    M = cfg.M;
    denom = 1 - sin_alpha - cos_alpha / M;

    if denom > 0.01
        range_est = delta_t * cfg.c / denom;
    else
        range_est = delta_t * cfg.c;
    end
    info.range_est = range_est;
end