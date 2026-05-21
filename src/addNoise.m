function signals_noisy = addNoise(signals, SNR_dB)
% ADDNOISE 添加高斯白噪声
%   signals - 干净信号 [n_samples x n_mics]
%   SNR_dB  - 信噪比 (dB)
% 返回:
%   signals_noisy - 加噪后的信号

    n_samples = size(signals, 1);
    n_mics = size(signals, 2);

    %% 计算每通道信号功率
    signal_power = mean(signals.^2, 1);

    %% 根据SNR计算噪声功率
    SNR_linear = 10^(SNR_dB / 10);
    noise_power = signal_power / SNR_linear;

    %% 生成噪声 (各通道独立)
    noise = randn(size(signals)) .* sqrt(noise_power);

    %% 添加噪声
    signals_noisy = signals + noise;
end