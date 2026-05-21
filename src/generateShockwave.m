function shock_wave = generateShockwave(cfg, miss_distance)
% GENERATESHOCKWAVE 生成激波(N波)信号
%   cfg           - 仿真配置结构体
%   miss_distance - 脱靶量 (弹道到麦克风的垂直距离, m)
% 返回:
%   shock_wave - N波时域信号 (列向量, 长度为 cfg.n_samples)
%
% 理论依据: 论文§2.1.1, N波持续时间公式(2-3)
% 波形参考: 论文图2.4

    c = cfg.c;
    M = cfg.M;
    v = cfg.v_bullet;
    d = cfg.d;
    f_length = cfg.f;
    fs = cfg.fs;
    n_samples = cfg.n_samples;

    %% 1. 计算马赫角 (验证超音速)
    if M <= 1
        error('子弹必须超音速 (M>1), 当前 M=%.2f', M);
    end
    mach_angle = asin(1/M);  % 马赫角 (rad)

    %% 2. 计算N波持续时间 T (公式2-3)
    % T = 1.82 * M * d / (c * (M^2-1)^(3/4)) * f^(1/4)
    T = 1.82 * M * d / (c * (M^2 - 1)^(3/4)) * f_length^(1/4);
    T = max(T, 2/fs);  % 至少2个采样点

    %% 3. 考虑脱靶量对N波宽度的影响
    % 脱靶量越大, N波被"展宽"(传播距离不同导致的到达时间散布)
    T_effective = T * (1 + miss_distance / 10 * 0.05);  % 每10米展宽5%

    %% 4. 生成N波脉冲
    n_nwave = round(T_effective * fs);
    n_nwave = max(n_nwave, 3);
    % 限制N波长度, 避免超出信号总长
    n_nwave = min(n_nwave, round(n_samples * 0.3));

    % 理想N波: 过零点对称, 先正后负
    t_nwave = (0:n_nwave-1)' / fs;
    t_mid = T_effective / 2;

    % N波包络: 高斯型窗口
    sigma = T_effective / 3;
    gauss_env = exp(-((t_nwave - t_mid) / sigma).^2);

    % 微分高斯 = N形 (用erf差分近似)
    t_step = 1/fs;
    t_shift = T_effective / 8;
    n_wave = exp(-((t_nwave - t_mid + t_shift) / (sigma*0.6)).^2) ...
           - exp(-((t_nwave - t_mid - t_shift) / (sigma*0.6)).^2);
    n_wave = n_wave .* gauss_env;  % 加窗

    %% 5. 尾部小扰动 (弹头尾部圆柱体效应, 论文图2.4)
    tail_start = round(n_nwave * 0.6);
    if tail_start < n_nwave
        tail_len = n_nwave - tail_start;
        t_tail = (0:tail_len-1)' / fs;
        tail_wave = 0.15 * exp(-t_tail / (T_effective*0.3)) ...
                  .* sin(2 * pi * 5000 * t_tail);
        n_wave(tail_start+1:end) = n_wave(tail_start+1:end) + tail_wave;
    end

    %% 6. 带通滤波 (激波主要能量在2k-7kHz)
    if cfg.shock_freq_range(2) < fs/2
        [b, a] = butter(4, cfg.shock_freq_range / (fs/2), 'bandpass');
        n_wave = filter(b, a, n_wave);
    end

    %% 7. 幅度随脱靶量衰减
    % 脱靶量越大, 到达麦克风时幅度越小
    amp_decay = 1 / (1 + miss_distance);
    shock_wave = n_wave / max(abs(n_wave) + eps) * cfg.shock_amp * amp_decay;

    %% 8. 填充到完整信号长度
    shock_wave_full = zeros(n_samples, 1);
    len_copy = min(length(shock_wave), n_samples);
    shock_wave_full(1:len_copy) = shock_wave(1:len_copy);

    shock_wave = shock_wave_full;

    %% 验证
    assert(~any(isnan(shock_wave)), '激波信号包含NaN');
    assert(~any(isinf(shock_wave)), '激波信号包含Inf');
end