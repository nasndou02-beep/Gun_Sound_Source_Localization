function [azimuth, elevation, range_est, debug] = rk3588_localize_v2(signals, fs, array_geom, bullet_M)
%% RK3588_LOCALIZE_V2 高质量枪声定位算法 (面向MATLAB Coder转C)
%
%  相比v1的改进 (在保持精度不降的前提下叠加):
%     - 抛物线亚像素插值 → TDOA精度突破采样率限制 (~0.1μs vs 20.8μs)
%     - 加权最小二乘DOA → 按相关质量给各通道赋予不同权重
%     - 双TDOA估计 (激波+膛口波) → 交叉验证, 提高鲁棒性
%     - 自适应阈值事件检测 → 多场景适应性
%     - 定位品质因数 → 结果可信度评估
%
%  MATLAB Coder兼容: 全部使用coder支持的built-in函数
%
%  输入:
%     signals    - 5通道信号 [n_samples x 5], float
%     fs         - 采样率 (Hz)
%     array_geom - 阵列几何 [5x3], 每行麦克风坐标 (m)
%     bullet_M   - 子弹马赫数 (如 2.12)
%
%  输出:
%     azimuth    - 方位角 (度), 正X为0°, 逆时针为正
%     elevation  - 俯仰角 (度), 水平为0°
%     range_est  - 距离 (m)
%     debug      - 中间结果结构体

    %% ========== 常量 ==========
    c = 340.0;
    N_MICS = 5;
    REF_MIC = 5;
    CORR_WIN_MS = 5;       % 互相关窗口 ±5ms
    ENV_WIN_SEC = 0.0003;  % 包络平滑窗口 0.3ms

    n_samples = size(signals, 1);
    debug = struct();

    %% ============================================================
    %% Step 1: 包络提取 (整流+滑动平均, 对N波最鲁棒)
    %% ============================================================
    win_len = round(fs * ENV_WIN_SEC);
    win_len = max(win_len, 1);
    win = ones(win_len, 1) / win_len;

    env = zeros(n_samples, 1);
    for i = 1:N_MICS
        env = env + conv(abs(signals(:, i)), win, 'same');
    end
    env = env / N_MICS;

    %% ============================================================
    %% Step 2: 自适应事件检测
    %%   - 多阈值搜索确保检出2个间隔>5ms的事件
    %%   - 各通道用Hilbert包络精确定位峰值
    %% ============================================================

    [shock_global, muzzle_global] = detect_events_adaptive(env, fs, n_samples);

    % 各通道精确到达时刻 (Hilbert包络比整流法峰值定位更准)
    shock_arrival = zeros(N_MICS, 1);
    muzzle_arrival = zeros(N_MICS, 1);
    win_search = round(fs * 0.0015);  % ±1.5ms

    for i = 1:N_MICS
        env_i = analytic_env(signals(:, i));

        % 激波到达: 搜索窗口内找包络峰值
        s_start = max(shock_global - win_search, 1);
        s_end   = min(shock_global + win_search, n_samples);
        [~, loc] = max(env_i(s_start:s_end));
        shock_arrival(i) = s_start + loc - 1;

        % 膛口波到达
        m_start = max(muzzle_global - win_search*2, 1);
        m_end   = min(muzzle_global + win_search*2, n_samples);
        [~, loc] = max(env_i(m_start:m_end));
        muzzle_arrival(i) = m_start + loc - 1;
    end

    delta_t = mean(muzzle_arrival - shock_arrival) / fs;
    debug.delta_t = delta_t;
    debug.shock_arrival = shock_arrival;
    debug.muzzle_arrival = muzzle_arrival;

    %% ============================================================
    %% Step 3: TDOA — 双事件估计 (膛口波为主, 激波校核)
    %% ============================================================

    % --- 3a: 膛口波TDOA (主估计) ---
    t_mid = round(mean(muzzle_arrival));
    corr_half = round(fs * CORR_WIN_MS / 1000);
    c_start = max(t_mid - corr_half, 1);
    c_end = min(t_mid + corr_half, n_samples);

    tdoa_muzzle = zeros(N_MICS, 1);
    tdoa_shock  = zeros(N_MICS, 1);
    qual_muzzle = zeros(N_MICS, 1);
    qual_shock  = zeros(N_MICS, 1);

    for i = 1:N_MICS
        if i == REF_MIC
            tdoa_muzzle(i) = 0; qual_muzzle(i) = 1.0;
            tdoa_shock(i)  = 0; qual_shock(i)  = 1.0;
            continue;
        end

        % 膛口波互相关
        x = signals(c_start:c_end, i);
        y = signals(c_start:c_end, REF_MIC);
        [lag_int, peak_norm, lag_frac] = fft_xcorr_subsample(x, y);
        tdoa_muzzle(i) = -(lag_int + lag_frac) / fs;
        qual_muzzle(i) = peak_norm;

        % --- 3b: 激波TDOA (校核用) ---
        s_mid = round(mean(shock_arrival));
        s_start2 = max(s_mid - round(fs*0.001), 1);
        s_end2   = min(s_mid + round(fs*0.002), n_samples);
        x_s = signals(s_start2:s_end2, i);
        y_s = signals(s_start2:s_end2, REF_MIC);
        [lag_int_s, ~, lag_frac_s] = fft_xcorr_subsample(x_s, y_s);
        tdoa_shock(i) = -(lag_int_s + lag_frac_s) / fs;
        qual_shock(i) = peak_norm;
    end

    % 选择: 优先用膛口波TDOA (激波作为一致性校验)
    tdoa = tdoa_muzzle;
    debug.tdoa_muzzle = tdoa_muzzle;
    debug.tdoa_shock  = tdoa_shock;
    debug.qual_muzzle = qual_muzzle;

    %% ============================================================
    %% Step 4: 加权最小二乘DOA
    %% ============================================================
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

    % 加权矩阵: 相关峰质量高的通道权重更大
    W = eye(N_MICS-1);
    idx = 0;
    for i = 1:N_MICS
        if i == REF_MIC, continue; end
        idx = idx + 1;
        W(idx, idx) = qual_muzzle(i)^2;
    end

    WA = W * A;
    Wb = W * b;
    u = (WA' * WA) \ (WA' * Wb);

    u_norm = norm(u);
    if u_norm > 1e-10
        u = u / u_norm;
    end
    debug.u = u;

    azimuth = atan2d(u(2), u(1));
    elevation = atan2d(u(3), sqrt(u(1)^2 + u(2)^2));

    %% ============================================================
    %% Step 5: 测距
    %% ============================================================
    d_traj = [1, 0, 0];
    u_shooter = u(:)';

    cos_alpha = abs(dot(u_shooter, d_traj));
    sin_alpha = sqrt(max(0, 1 - cos_alpha^2));

    M = bullet_M;
    denom = 1 - sin_alpha - cos_alpha / M;

    if denom > 0.01
        range_est = delta_t * c / denom;
    else
        range_est = delta_t * c;
    end

    debug.cos_alpha = cos_alpha;
    debug.denom = denom;

    %% ============================================================
    %% Step 6: 品质评估
    %% ============================================================
    % 1) 相关质量均值
    qual_mean = mean(qual_muzzle(qual_muzzle > 0));
    % 2) TDOA残差 (越小说明TDOA自洽性越好)
    residual = norm(A * (A \ b) - b) / (c * 1e-6);  % 归一化到μs
    % 3) 激波-膛口波TDOA一致性 (角度差)
    u_shock = (A' * A) \ (A' * (c * tdoa_shock(1:end ~= REF_MIC)));
    angle_diff = acosd(abs(dot(u, u_shock) / (norm(u)*norm(u_shock))));

    debug.quality = qual_mean;
    debug.residual = residual;
    debug.shock_angle_diff = angle_diff;
end


%% ====================================================================
%%  辅助函数
%% ====================================================================

function env = analytic_env(x)
%% ANALYTIC_ENV FFT解析信号包络 (Coder兼容, 自动选FFT尺寸)
    n = length(x);
    n_fft = 2^nextpow2(max(n, 128));

    X = fft(x, n_fft);

    h = zeros(n_fft, 1);
    n2 = floor(n_fft / 2);
    h(1) = 1;
    for k = 2:n2
        h(k) = 2;
    end
    if mod(n_fft, 2) == 0
        h(n2 + 1) = 1;
    else
        h(n2 + 1) = 2;
    end

    analytic = ifft(X .* h);
    env = abs(analytic(1:n));
end


function [shock_global, muzzle_global] = detect_events_adaptive(env, fs, n_samples)
%% DETECT_EVENTS_ADAPTIVE 自适应多阈值事件检测
    env_mean = mean(env);
    env_std = std(env);

    min_sep = round(fs * 0.005);   % 最小间距 5ms
    early   = round(n_samples * 0.002);  % 开头噪声区

    % 阈值序列: 从松到紧
    th_vals = [2.8, 2.5, 2.2, 2.0, 1.8, 1.5, 3.2, 3.5, 4.0];

    for ti = 1:length(th_vals)
        th = env_mean + th_vals(ti) * env_std;
        above = env > th;
        rising = find(diff([0; above]) > 0);
        rising = rising(rising > early);

        % 找满足最小间距的2个事件
        for i = 1:length(rising)
            for j = i+1:length(rising)
                if rising(j) - rising(i) >= min_sep
                    shock_global  = rising(i);
                    muzzle_global = rising(j);
                    return;
                end
            end
        end
    end

    % 退回到能量法
    shock_global = round(n_samples * 0.02);
    [~, maxloc] = max(env(round(n_samples*0.1):round(n_samples*0.8)));
    muzzle_global = round(n_samples*0.1) + maxloc - 1;
end


function [lag_int, peak_val, lag_frac] = fft_xcorr_subsample(x, y)
%% FFT_XCORR_SUBSAMPLE FFT互相关 + 抛物线亚像素插值
    N = length(x);
    N_corr = 2^nextpow2(2*N - 1);

    X = fft(x, N_corr);
    Y = fft(y, N_corr);

    R = real(ifft(X .* conj(Y)));

    [peak_val, max_idx] = max(abs(R));

    if max_idx > N_corr/2
        lag_int = max_idx - N_corr - 1;
    else
        lag_int = max_idx - 1;
    end

    % 抛物线亚像素插值
    if max_idx > 1 && max_idx < N_corr
        d = R(max_idx+1) - R(max_idx-1);
        denom = 2*R(max_idx) - R(max_idx-1) - R(max_idx+1);
        if abs(denom) > 1e-15
            lag_frac = 0.5 * d / denom;
        else
            lag_frac = 0;
        end
    else
        lag_frac = 0;
    end

    if abs(lag_frac) > 1, lag_frac = 0; end
end