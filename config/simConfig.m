function cfg = simConfig()
% SIMCONFIG 仿真参数配置
% 返回包含所有仿真参数的结构体
% 阵列: 5元四棱锥阵, 底座30mm×30mm, 中心高度20mm
% 采样率: 48kHz

    %% 物理常数
    cfg.c = 340;            % 声速 (m/s)
    cfg.rho_air = 1.225;    % 空气密度 (kg/m^3)
    cfg.P0 = 101325;        % 大气压强 (Pa)

    %% 子弹参数 (AK-47 7.62mm 典型值)
    cfg.v_bullet = 720;     % 子弹初速 (m/s)
    cfg.M = cfg.v_bullet / cfg.c;  % 马赫数
    cfg.d = 7.62e-3;        % 弹头直径 (m)
    cfg.f = 26e-3;          % 弹头长度 (m)
    cfg.bullet_mass = 7.9e-3; % 弹头质量 (kg)

    %% ★★★★★ 阵列参数 (正方向旋转45°十字阵) ★★★★★
    cfg.n_mics = 5;
    % 正方形边长 30mm, 旋转45°使四角落在 X/Y 轴上
    % 中心到角点距离 = 边长/√2 = 30/√2 ≈ 21.2mm
    d = 0.030 / sqrt(2);   % 中心到角点距离 ≈ 21.2mm
    height = 0.020;         % 高 20mm
    cfg.mic_positions = [
        -d,    0,    0;      % Mic1: X负方向
         0,   -d,    0;      % Mic2: Y负方向 (靠近弹道侧)
         d,    0,    0;      % Mic3: X正方向
         0,    d,    0;      % Mic4: Y正方向
         0,    0,    height; % Mic5: 中心垂直架高
    ];
    % 场景示意 (俯视图):
    %          弹道方向 ──────────→ X
    %                     Y↑
    %                      |   Mic4 (0, +21.2mm)
    %                      |  ↙
    %      Mic1 ────── Mic5(0,0) ────── Mic3  → X
    %   (-21.2, 0)          ↘
    %                      Mic2 (0, -21.2mm) ← 靠近弹道侧

    %% 采样参数
    cfg.fs = 48000;         % 采样率 (Hz) ★ 采集板实际采样率
    cfg.duration = 0.08;    % 信号时长 (s) 80ms 足够捕捉激波+膛口波
    cfg.n_samples = round(cfg.fs * cfg.duration);
    cfg.t = (0:cfg.n_samples-1)' / cfg.fs;

    %% 场景参数 (射手-弹道-阵列空间关系)
    cfg.shooter_pos = [0, 0, 0];        % 射手位置 (m)
    cfg.trajectory_dir = [1, 0, 0];     % 弹道方向 (单位向量, 沿X轴)
    cfg.array_center = [30, 5, 1.5];    % 阵列中心 (m) 默认30m距离, 侧偏5m, 高1.5m

    %% 膛口波参数
    cfg.muzzle_freq_range = [300, 1000];  % 频带 (Hz)
    cfg.muzzle_amp = 1.0;                  % 归一化幅度

    %% 激波参数
    cfg.shock_freq_range = [2000, 7000];  % 频带 (Hz)
    cfg.shock_amp = 1.5;                   % 归一化幅度(通常大于膛口波)

    %% 环境噪声
    cfg.SNR = 15;           % 信噪比 (dB)
    cfg.temp = 20;          % 温度 (°C)
end