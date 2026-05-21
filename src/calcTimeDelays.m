function [delays_muzzle, delays_shock, miss_distances, shock_amps] = calcTimeDelays(cfg)
% CALCTIMEDELAYS 计算各麦克风的膛口波和激波到达时延
%   cfg - 仿真配置结构体
% 返回:
%   delays_muzzle  - 膛口波到达各麦克风的绝对时延 (s), [n_mics x 1]
%   delays_shock   - 激波到达各麦克风的绝对时延 (s),  [n_mics x 1]
%   miss_distances - 各麦克风的脱靶量 (m)
%   shock_amps     - 各麦克风激波幅度因子
%
% 理论依据:
%   膛口波: 论文§2.1.2, 球面波以声速从射手直达麦克风
%   激波:   论文§2.1.1 + 公式(2-6)~(2-8),
%           子弹飞到弹道最近点P后, 激波以声速传播到麦克风

    c = cfg.c;
    v = cfg.v_bullet;
    mic_pos = cfg.mic_positions;        % [n_mics x 3], 相对阵列中心的局部坐标
    array_center = cfg.array_center(:)'; % 1x3 全局坐标
    shooter = cfg.shooter_pos(:)';       % 1x3 全局坐标
    traj_dir = cfg.trajectory_dir(:)' / norm(cfg.trajectory_dir);  % 1x3 单位向量
    n_mics = cfg.n_mics;

    delays_muzzle = zeros(n_mics, 1);
    delays_shock = zeros(n_mics, 1);
    miss_distances = zeros(n_mics, 1);
    shock_amps = zeros(n_mics, 1);

    for i = 1:n_mics
        % 麦克风全局坐标 = 阵列中心 + 麦克风相对偏移
        mic_global = array_center + mic_pos(i, :);

        %% === 膛口波时延 ===
        % 射手到麦克风的直线距离
        dist_shooter_to_mic = norm(mic_global - shooter);
        delays_muzzle(i) = dist_shooter_to_mic / c;

        %% === 激波时延 ===
        % 麦克风到弹道直线的垂足 P_point
        % 弹道直线方程: shooter + t * traj_dir
        t_param = dot(mic_global - shooter, traj_dir);
        P_point = shooter + t_param * traj_dir;

        % 脱靶量 = 麦克风到弹道的垂直距离
        miss_dist = norm(mic_global - P_point);
        miss_distances(i) = miss_dist;

        % 子弹从射手飞到P点的时间
        t_bullet_to_P = t_param / v;

        % 激波以声速从P点传播到麦克风的时间
        t_shock_from_P = miss_dist / c;

        % 总激波时延 = 子弹飞行时间 + 声波传播时间
        delays_shock(i) = t_bullet_to_P + t_shock_from_P;

        %% 激波幅度因子 (距离衰减)
        % 脱靶量越大, 到达幅度越小
        shock_amps(i) = 1 / (1 + miss_dist);
    end

    %% 结果对齐: 以最早到达的事件为时间零点
    % 通常激波先到(弹道方向上的麦克风), 膛口波后到
    min_delay = min([delays_muzzle; delays_shock]);
    delays_muzzle = delays_muzzle - min_delay;
    delays_shock = delays_shock - min_delay;
end