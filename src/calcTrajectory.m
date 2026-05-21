function [traj_points, mach_angle] = calcTrajectory(cfg)
% CALCTRAJECTORY 计算子弹弹道和马赫锥几何
%   cfg - 仿真配置结构体
% 返回:
%   traj_points - 弹道上的离散点坐标 [n_points x 3]
%   mach_angle  - 马赫角 (rad)

    M = cfg.M;
    shooter = cfg.shooter_pos(:)';      % 1x3
    traj_dir = cfg.trajectory_dir(:)' / norm(cfg.trajectory_dir);  % 1x3 单位向量

    %% 1. 计算马赫角
    if M > 1
        mach_angle = asin(1/M);  % θ = arcsin(1/M)
    else
        mach_angle = pi/2;
        warning('子弹非超音速 (M=%.2f), 不产生马赫锥', M);
    end

    %% 2. 确定弹道覆盖范围
    array_center = cfg.array_center(:)';

    % 射手到阵列中心的距离
    dist_to_array = norm(array_center - shooter);

    % 阵列中心在弹道方向上的投影距离
    t_proj = dot(array_center - shooter, traj_dir);

    % 弹道范围: 从射手到阵列后方足够远处
    t_start = 0;                        % 射手位置
    t_end = max(dist_to_array * 2, 100); % 延伸到阵列后方

    n_points = 2000;
    t_param = linspace(t_start, t_end, n_points)';

    %% 3. 生成弹道点
    traj_points = shooter + t_param .* traj_dir;

    %% 4. 计算速度衰减 (简化模型: 指数衰减)
    % 实际子弹因空气阻力减速, 这里用简化模型
    % v(x) = v0 * exp(-x / L), L为特征衰减距离
    L_decay = 500;  % 特征衰减距离 (m)
    v_decay = cfg.v_bullet * exp(-t_param / L_decay);
    % 注意: 当速度衰减到低于声速时, 激波消失
    % 这里仅记录, 实际仿真中若M<1则无激波
end