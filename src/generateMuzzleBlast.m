function muzzle_wave = generateMuzzleBlast(cfg, distance)
% GENERATEMUZZLEBLAST 生成膛口波信号
%   cfg      - 仿真配置结构体
%   distance - 射手到麦克风的距离 (m)
% 返回:
%   muzzle_wave - 膛口波时域信号 (列向量, 长度为 cfg.n_samples)
%
% 理论依据: 论文§2.1.2, 膛口波为球面波, 主频300-1000Hz
% 波形参考: 论文图2.6

    fs = cfg.fs;
    n_samples = cfg.n_samples;
    t = cfg.t;

    %% 1. 生成膛口波脉冲包络
    % 膛口波近似为指数衰减的振荡 (论文图2.6)
    % 脉冲主峰持续时间 ~2ms
    tau_attack = 0.0003;   % 上升时间 (s)
    tau_decay = 0.0015;    % 衰减时间常数 (s)

    % 攻击阶段: 线性上升
    attack_len = round(tau_attack * fs);
    attack_env = linspace(0, 1, attack_len)';

    % 衰减阶段: 指数下降
    decay_len = n_samples - attack_len;
    if decay_len > 0
        t_decay = (0:decay_len-1)' / fs;
        decay_env = exp(-t_decay / tau_decay);
    else
        decay_env = [];
    end
    envelope = [attack_env; decay_env];
    envelope = envelope(1:n_samples);

    %% 2. 生成多频载波 (模拟膛口波复杂频谱)
    % 主频范围 300-1000Hz, 使用多个频率叠加
    f_center = mean(cfg.muzzle_freq_range);
    f1 = cfg.muzzle_freq_range(1);
    f2 = cfg.muzzle_freq_range(2);

    carrier  =       sin(2*pi*f_center * t);  % 主频
    carrier = carrier + 0.6 * sin(2*pi*f1 * t);  % 低频分量
    carrier = carrier + 0.3 * sin(2*pi*f2 * t);  % 高频分量
    carrier = carrier + 0.2 * sin(2*pi*1.5*f_center * t);  % 泛音

    % 归一化载波
    carrier = carrier / max(abs(carrier));

    %% 3. 合成膛口波
    muzzle_wave = envelope .* carrier;

    %% 4. 带通滤波 (保持在300-1000Hz)
    if cfg.muzzle_freq_range(2) < fs/2
        [b, a] = butter(4, cfg.muzzle_freq_range / (fs/2), 'bandpass');
        muzzle_wave = filter(b, a, muzzle_wave);
    end

    %% 5. 幅度随距离衰减 (球面波: 1/r)
    amp_decay = 1 / max(distance, 1);
    muzzle_wave = muzzle_wave / max(abs(muzzle_wave) + eps) * cfg.muzzle_amp * amp_decay;

    %% 验证
    assert(~any(isnan(muzzle_wave)), '膛口波信号包含NaN');
    assert(~any(isinf(muzzle_wave)), '膛口波信号包含Inf');
end