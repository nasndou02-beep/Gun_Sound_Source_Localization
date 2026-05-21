function file_list = exportData(signals, cfg, file_prefix)
% EXPORTDATA 导出仿真数据供硬件测试
%   signals     - 多通道信号 [n_samples x n_mics]
%   cfg         - 仿真配置
%   file_prefix - 输出文件前缀 (字符串)
% 返回:
%   file_list   - 输出文件路径列表 (cell array)

    %% 确保输出目录存在
    output_dir = 'output';
    if ~exist(output_dir, 'dir')
        mkdir(output_dir);
    end

    fs = cfg.fs;
    n_mics = cfg.n_mics;
    n_samples = size(signals, 1);
    file_list = {};

    %% 1. 导出为 MAT 文件 (MATLAB 格式, 最完整)
    mat_path = fullfile(output_dir, [file_prefix, '_data.mat']);
    save(mat_path, 'signals', 'fs', 'cfg');
    file_list{end+1} = mat_path;

    %% 2. 导出为 CSV (通用格式, 每列一个通道)
    csv_path = fullfile(output_dir, [file_prefix, '_data.csv']);
    dlmwrite(csv_path, signals, 'precision', '%.8f');
    file_list{end+1} = csv_path;

    %% 3. 导出为 WAV (多通道音频文件, 可直接播放/分析)
    wav_path = fullfile(output_dir, [file_prefix, '_data.wav']);
    % 归一化到 [-1, 1]
    sig_wav = signals / max(abs(signals(:)) + eps);
    audiowrite(wav_path, sig_wav, fs, 'BitsPerSample', 16);
    file_list{end+1} = wav_path;

    %% 4. 导出通道分离 CSV (每通道独立文件, 便于采集板逐通道加载)
    for i = 1:n_mics
        ch_path = fullfile(output_dir, sprintf('%s_ch%d.csv', file_prefix, i));
        dlmwrite(ch_path, signals(:, i), 'precision', '%.8f');
        file_list{end+1} = ch_path;
    end

    %% 5. 导出配置信息文本
    txt_path = fullfile(output_dir, [file_prefix, '_config.txt']);
    fid = fopen(txt_path, 'w');
    fprintf(fid, '枪声仿真配置信息\n');
    fprintf(fid, '================\n\n');
    fprintf(fid, '[阵列参数]\n');
    fprintf(fid, '麦克风数量: %d\n', cfg.n_mics);
    fprintf(fid, '阵列布局: 十字形五元阵 (X轴Mic1-Mic3, Y轴Mic2-Mic4, 中心垂直高20mm)\n');
    fprintf(fid, '采样率: %d Hz\n', cfg.fs);
    fprintf(fid, '信号时长: %.1f ms (%d 采样点)\n\n', ...
            n_samples/fs*1000, n_samples);
    fprintf(fid, '[弹道参数]\n');
    fprintf(fid, '子弹速度: %.1f m/s\n', cfg.v_bullet);
    fprintf(fid, '马赫数: %.2f\n', cfg.M);
    fprintf(fid, '弹头直径: %.2f mm\n', cfg.d*1000);
    fprintf(fid, '弹头长度: %.2f mm\n\n', cfg.f*1000);
    fprintf(fid, '[场景参数]\n');
    fprintf(fid, '射手位置: (%.1f, %.1f, %.1f) m\n', cfg.shooter_pos);
    fprintf(fid, '阵列中心: (%.1f, %.1f, %.1f) m\n', cfg.array_center);
    fprintf(fid, '弹道方向: (%.1f, %.1f, %.1f)\n', cfg.trajectory_dir);
    fprintf(fid, '信噪比: %.1f dB\n', cfg.SNR);
    fclose(fid);
    file_list{end+1} = txt_path;

    %% 输出报告
    fprintf('\n========================================\n');
    fprintf('数据导出完成! 输出目录: %s\n', output_dir);
    fprintf('========================================\n');
    for i = 1:length(file_list)
        [~, name, ext] = fileparts(file_list{i});
        fprintf('  %s%s\n', name, ext);
    end
    fprintf('========================================\n\n');
end