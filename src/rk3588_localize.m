function [azimuth, elevation, range_est, debug] = rk3588_localize(signals, fs, array_geom, bullet_M)
% RK3588_LOCALIZE 面向RK3588移植的枪声定位算法(MATLAB原型)
%   输入: 直接模拟RK3588上C语言的函数接口
%
%   signals    - 5通道信号 [n_samples x 5], float类型
%   fs         - 采样率 (Hz), 如 48000
%   array_geom - 阵列几何 [5x3], 每行一个麦克风坐标 (m)
%   bullet_M   - 子弹马赫数 (如 2.12)
%
%   返回:
%   azimuth    - 方位角 (度)
%   elevation  - 俯仰角 (度)
%   range_est  - 距离 (m)
%   debug      - 中间结果结构体
%
%   === RK3588移植说明 ===
%   每个步骤都有标注 [C移植难度] 和替代建议
%   RK3588建议用 NEON优化 + ARM CMSIS-DSP库

    %% 常量定义 (移植时改为 #define)
    c = 340.0;          % 声速 m/s
    N_MICS = 5;         % 麦克风数量
    REF_MIC = 5;        % 参考麦克风 (中心)
    N_FFT = 2048;       % FFT点数 (>= 信号长度即可)

    n_samples = size(signals, 1);
    debug = struct();

    %% ============================================================
    %% Step 1: 信号预处理 - 提取包络
    %% [C移植: 简单, 用全波整流+滑动平均代替Hilbert]
    %% ============================================================

    % 全波整流 (C: abs() 函数)
    signals_abs = abs(signals);

    % 滑动平均低通 (C: 环形缓冲区 + 累加器)
    win_len = round(fs * 0.0003);  % 0.3ms窗口
    win_len = max(win_len, 1);
    env = zeros(n_samples, 1);
    for i = 1:N_MICS
        env = env + conv(signals_abs(:, i), ones(win_len,1)/win_len, 'same');
    end
    env = env / N_MICS;

    %% ============================================================
    %% Step 2: 事件检测 - 找激波和膛口波到达时刻
    %% [C移植: 简单, 纯循环操作]
    %% ============================================================

    % 自适应阈值
    threshold = mean(env) + 2.0 * std(env);

    % 找所有超过阈值的上升沿
    above = env > threshold;
    rising = diff([0; above]);
    peak_starts = find(rising > 0);

    % 取前两个显著事件
    shock_global = peak_starts(1);
    if length(peak_starts) >= 2
        muzzle_global = peak_starts(2);
    else
        muzzle_global = round(n_samples * 0.6);
    end

    % 各通道精确到达时刻
    shock_arrival = zeros(N_MICS, 1);
    muzzle_arrival = zeros(N_MICS, 1);
    win_search = round(fs * 0.001);  % 搜索窗口 ±1ms

    for i = 1:N_MICS
        env_i = conv(abs(signals(:, i)), ones(win_len,1)/win_len, 'same');

        % 激波到达: shock_global附近找峰值
        s_win = max(shock_global - win_search, 1) : ...
                min(shock_global + win_search, n_samples);
        if length(s_win) > 2
            [~, loc] = max(env_i(s_win));
            shock_arrival(i) = s_win(1) + loc - 1;
        else
            shock_arrival(i) = shock_global;
        end

        % 膛口波到达: muzzle_global附近找峰值
        m_win = max(muzzle_global - win_search*2, 1) : ...
                min(muzzle_global + win_search*2, n_samples);
        if length(m_win) > 2
            [~, loc] = max(env_i(m_win));
            muzzle_arrival(i) = m_win(1) + loc - 1;
        else
            muzzle_arrival(i) = muzzle_global;
        end
    end

    % 激波-膛口波时延差
    delta_t = mean(muzzle_arrival - shock_arrival) / fs;
    debug.delta_t = delta_t;
    debug.shock_arrival = shock_arrival;
    debug.muzzle_arrival = muzzle_arrival;

    %% ============================================================
    %% Step 3: TDOA估计 - FFT互相关
    %% [C移植: 用FFT库实现, RK3588有NEON优化的FFT]
    %% 替代方案: 直接用时域互相关 (信号短时可接受)
    %% ============================================================

    % 截取膛口波附近 ±3ms 用于互相关
    t_mid = round(mean(muzzle_arrival));
    corr_half = round(fs * 0.003);
    c_start = max(t_mid - corr_half, 1);
    c_end   = min(t_mid + corr_half, n_samples);
    corr_len = c_end - c_start + 1;

    tdoa = zeros(N_MICS, 1);

    for i = 1:N_MICS
        if i == REF_MIC
            tdoa(i) = 0;
            continue;
        end

        x = signals(c_start:c_end, i);
        y = signals(c_start:c_end, REF_MIC);

        % ---- FFT互相关实现 (可移植到C) ----
        % Rxy(τ) = IFFT( FFT(x) × conj(FFT(y)) )
        % ★ 移植时: 用 ARM CMSIS-DSP 的 arm_rfft_f32()

        N_corr = 2^nextpow2(2*corr_len - 1);  % 补零到2的幂
        X = fft(x, N_corr);
        Y = fft(y, N_corr);
        R = ifft(X .* conj(Y));

        % 找峰值
        [~, max_idx] = max(abs(R));

        % 转换lag (R从0开始, 0对应lag=0)
        if max_idx > N_corr/2
            lag = max_idx - N_corr - 1;
        else
            lag = max_idx - 1;
        end

        % ★ τ = -lag/fs  (同之前分析的符号修正)
        tdoa(i) = -lag / fs;
    end

    debug.tdoa = tdoa;

    %% ============================================================
    %% Step 4: DOA解算
    %% [C移植: 固定矩阵运算, 可预计算伪逆]
    %% 因为阵列几何固定, (A^T A)^{-1} A^T 可提前算好存成常量
    %% ============================================================

    % 构建矩阵
    r_ref = array_geom(REF_MIC, :);
    A = zeros(N_MICS-1, 3);
    b = zeros(N_MICS-1, 1);

    idx = 0;
    for i = 1:N_MICS
        if i == REF_MIC, continue; end
        idx = idx + 1;
        A(idx, :) = array_geom(i, :) - r_ref;
        b(idx) = c * tdoa(i);
    end

    % ★ 移植优化: 对固定阵列, pinv_A = pinv(A) 可预计算为常量
    pinv_A = (A' * A) \ A';  % 伪逆
    u = pinv_A * b;

    % 单位化
    u_norm = norm(u);
    if u_norm > 1e-10
        u = u / u_norm;
    end
    debug.u = u;

    % 方位角 (度)
    azimuth = atan2d(u(2), u(1));

    % 俯仰角 (度)
    elevation = atan2d(u(3), sqrt(u(1)^2 + u(2)^2));

    %% ============================================================
    %% Step 5: 测距
    %% [C移植: 纯算术运算]
    %% ============================================================

    % 弹道方向 (已知: 沿X轴)
    d_traj = [1, 0, 0];
    u_shooter = u(:)';

    % u 与弹道方向的夹角 α
    cos_alpha = abs(dot(u_shooter, d_traj));
    sin_alpha = sqrt(max(0, 1 - cos_alpha^2));

    M = bullet_M;
    denom = 1 - sin_alpha - cos_alpha / M;

    if denom > 0.01
        range_est = delta_t * c / denom;
    else
        range_est = delta_t * c;  % 简化估计
    end

    debug.cos_alpha = cos_alpha;
    debug.denom = denom;
end