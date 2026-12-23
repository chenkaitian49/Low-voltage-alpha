function stability = computeEEGStability(signal, fs, cfg)
% computeEEGStability - 计算EEG/MUA信号在各频段的时域稳定性
%
% 功能描述:
%   通过计算信号包络的滑动标准差的变异系数(CV)来评估信号稳定性。
%   稳定性定义为 1/CV，数值越大表示信号越稳定。
%   分别计算全频带和各指定频段的稳定性。
%
% 语法:
%   stability = computeEEGStability(signal, fs, cfg)
%
% 输入参数:
%   signal - 1D数组，输入的EEG/MUA信号 (已预处理)
%   fs     - 标量，信号采样率 (Hz)，例如 500 Hz
%   cfg    - 配置结构体，包含以下字段:
%            .freqBands    - Nx2矩阵，频段定义 [低频, 高频] (Hz)
%                            例如: [0.5 4; 4 8; 8 14; 14 30; 30 50; 50 80]
%            .stabilityWin - 标量，计算滑动标准差的窗口长度 (秒)
%                            推荐值: 1 秒
%
% 输出参数:
%   stability - 1x(N+1)数组，稳定性指标
%               stability(1)     : 全频带(宽带)稳定性
%               stability(2:end) : 各频段稳定性，顺序与freqBands一致
%               NaN表示无法计算(如信号过短或包络均值为零)
%
% 算法说明:
%   1. 对于全频带: 直接计算原始信号的Hilbert包络
%   2. 对于各频段: 先用4阶Butterworth带通滤波(butter+filtfilt)，再计算Hilbert包络
%   3. 计算包络的滑动标准差 (movstd)
%   4. CV = std(movstd) / mean(movstd)
%   5. stability = 1 / CV (越大越稳定)
%
% 依赖函数:
%   hilbert (Signal Processing Toolbox)
%   butter, filtfilt (Signal Processing Toolbox)
%   movstd (MATLAB内置)
%
% 兼容性说明:
%   本版本使用 butter() 函数设计滤波器，返回 [b, a] 系数，
%   兼容 FieldTrip 工具箱环境下的 filtfilt 函数。
%
% 使用示例:
%   %% 示例1: 基本用法
%   % 配置参数
%   cfg.freqBands = [0.5 4; 4 8; 8 14; 14 30; 30 50; 50 80];
%   cfg.stabilityWin = 1;  % 1秒窗口
%   cfg.bandNames = {'Delta','Theta','Alpha','Beta','Gamma','HGamma'};
%   
%   % 假设 EEG_signal 是预处理后的信号，采样率 fs = 500 Hz
%   fs = 500;
%   stability = computeEEGStability(EEG_signal, fs, cfg);
%   
%   % 显示结果
%   fprintf('宽带稳定性: %.4f\n', stability(1));
%   for i = 1:length(cfg.bandNames)
%       fprintf('%s 稳定性: %.4f\n', cfg.bandNames{i}, stability(i+1));
%   end
%
%   %% 示例2: 自定义配置
%   cfg2.freqBands = [1 4; 4 8; 8 13; 13 30]; % 4个频段
%   cfg2.stabilityWin = 0.5;  % 0.5秒窗口
%   stab = computeEEGStability(EEG_signal, 256, cfg2);
%   % stab 为 1x5 数组: [宽带, Delta, Theta, Alpha, Beta]
%
%   %% 示例3: 批量处理多通道
%   nChannels = 64;
%   cfg.freqBands = [0.5 4; 4 8; 8 14; 14 30; 30 50; 50 80];
%   cfg.stabilityWin = 1;
%   
%   stabilityAll = zeros(nChannels, 7);
%   for ch = 1:nChannels
%       stabilityAll(ch, :) = computeEEGStability(EEG_data(ch, :), fs, cfg);
%   end
%
% 注意事项:
%   - 信号长度应至少为 stabilityWin * fs * 3 个样本点
%   - 各频段的上限频率不应超过 fs/2 (Nyquist频率)
%   - 返回NaN表示该频段无法计算稳定性
%
% 作者: 改编自analyzeDepthFeatures_full2.m
% 日期: 2025
% 版本: 1.1 (修复FieldTrip兼容性问题)

%% 输入参数检查
if nargin < 3
    error('computeEEGStability:输入参数不足，需要 signal, fs, cfg');
end

if ~isvector(signal)
    error('computeEEGStability:signal 必须是一维向量');
end

signal = signal(:)'; % 确保为行向量

if fs <= 0
    error('computeEEGStability:采样率 fs 必须为正数');
end

% 检查cfg结构体必要字段
if ~isfield(cfg, 'freqBands')
    error('computeEEGStability:cfg 缺少 freqBands 字段');
end
if ~isfield(cfg, 'stabilityWin')
    warning('computeEEGStability:cfg 缺少 stabilityWin 字段，使用默认值 1 秒');
    cfg.stabilityWin = 1; %修改默认窗宽原来为1
end

freqBands = cfg.freqBands;
stabilityWin = cfg.stabilityWin;

if size(freqBands, 2) ~= 2
    error('computeEEGStability:freqBands 必须是 Nx2 矩阵');
end

nBands = size(freqBands, 1);
winSamples = round(fs * stabilityWin); % 窗口样本数

% 检查信号长度
if length(signal) < winSamples * 2
    warning('computeEEGStability:信号长度过短，结果可能不可靠');
end

%% 初始化输出
% 输出: [宽带稳定性, 频段1稳定性, ..., 频段N稳定性]
stability = nan(1, nBands + 1);

%% 1. 计算全频带(宽带)稳定性
envelope = abs(hilbert(signal));
movstdVal = movstd(envelope, winSamples, 'Endpoints', 'discard');

if ~isempty(movstdVal) && mean(movstdVal) > 0
    CV = std(movstdVal) / mean(movstdVal); % 变异系数
    stability(1) = 1 / CV; % 稳定性 = 1/CV
end

%% 2. 计算各频段稳定性
for i = 1:nBands
    % 检查频段有效性
    lowFreq = freqBands(i, 1);
    highFreq = freqBands(i, 2);
    
    % 频率必须在有效范围内
    if lowFreq <= 0 || highFreq >= fs/2
        warning('computeEEGStability:频段 [%.1f, %.1f] Hz 无效，跳过', lowFreq, highFreq);
        continue;
    end
    
    try
        % ============================================================
        % 修改: 使用 butter() 代替 designfilt()
        % 这样返回的是 [b, a] 系数，兼容 FieldTrip 的 filtfilt
        % ============================================================
        
        % 计算归一化频率 (相对于Nyquist频率)
        Wn = [lowFreq, highFreq] / (fs / 2);
        
        % 4阶Butterworth带通滤波器 (实际为8阶，因为带通是两个4阶级联)
        filterOrder = 4;
        [b, a] = butter(filterOrder, Wn, 'bandpass');
        
        % 零相位滤波 (使用 [b, a] 系数格式，兼容FieldTrip)
        sigFilt = filtfilt(b, a, signal);
        
        % 计算包络
        envelope = abs(hilbert(sigFilt));
        
        % 计算滑动标准差
        movstdVal = movstd(envelope, winSamples, 'Endpoints', 'discard');
        
        if ~isempty(movstdVal) && mean(movstdVal) > 0
            CV = std(movstdVal) / mean(movstdVal);
            stability(i + 1) = 1 / CV;
        end
    catch ME
        warning('computeEEGStability:频段 %d [%.1f-%.1f Hz] 计算失败: %s', ...
                i, lowFreq, highFreq, ME.message);
    end
end

end
