%% 设备类型及通道数对 EEG 指标与预后关联的影响
% 校正 EEG 设备(Device)与通道数(Channel)后，检验主频(Mean_Freq_Hz)、
% 宽带波幅(Broadband_Amplitude_Mean)、稳定性(DeltaTheta_Stability,
% Alpha_Stability)是否仍然稳健。
%
% 两步分析：
%   第一步 设备/通道 与 各指标 是否相关 (Wilcoxon 秩和检验 / ranksum)
%   第二步 加入 Device+Channel 协变量后, 指标的标准化效应量(OR,含95%CI)是否基本不变
%          (logistic regression: GoodOutcome ~ z + Device + Channel)
%
% 输出:
%   - DeviceChannel_Robustness_report.txt   文字报告
%   - DeviceChannel_Robustness_results.xlsx 两步原始结果(分sheet)
%   - Robustness_SummaryTable.xlsx          可投稿的稳健性汇总表(第一步+第二步合并,含95%CI)
%
% 依赖: Statistics and Machine Learning Toolbox (ranksum, fitglm, coefCI)
%


clear; clc;

%% 0. 输入与输出路径
inputXlsx = 'E:\WorkPlace\低波幅快波机器学习excel-最高占比\合并结果_v4_filled.xlsx';   % <-- 输入Excel路径
outputDir = 'F:\EEG\LowVoltageResearch\OutputResult\V3\设备通道矫正';                    % <-- 输出目录

if ~exist(outputDir, 'dir'); mkdir(outputDir); end
logFile = fullfile(outputDir, 'DeviceChannel_Robustness_report.txt');
fid = fopen(logFile, 'w', 'n', 'UTF-8');

%% ========== 1. 读取数据 (按原始表头精确定位列, 兼容旧版MATLAB) ==========
T = readtable(inputXlsx);
% 旧版readtable会把带空格/括号/中文的表头自动改名, 故单独读首行原始表头,
% 按列位置(顺序一致)去T中取对应列。
rawHeader = readcell(inputXlsx, 'Range', '1:1');   % 读第一行原始表头
rawHeader = string(rawHeader(:)');
getcol = @(name) T{:, find(strcmp(rawHeader, name), 1)};

Group   = getcol('Group(HA=1 HTD=2 LA=3 LTD=4)');
Device  = getcol('Device ( GD=1 NGL=2)');
Channel = getcol('Channel');
ScoreChg= getcol('Score change');

Freq   = getcol('Mean_Freq_Hz');
Amp    = getcol('Broadband_Amplitude_Mean');
DTstab = getcol('DeltaTheta_Stability');
Astab  = getcol('Alpha_Stability');

% 主导频率稳定性(合并): 主频>8Hz取α稳定性, 否则取θ稳定性。
% 主频缺失(NaN)时该合并稳定性也记为NaN。
DomStab = nan(size(Freq));
useAlpha = Freq > 8;            % NaN>8 = false, 故缺失值不会误判为alpha
useTheta = Freq <= 8 & ~isnan(Freq);
DomStab(useAlpha) = Astab(useAlpha);
DomStab(useTheta) = DTstab(useTheta);

% 量表评分变化大于 0 定义为预后良好。
GoodOutcome = double(ScoreChg > 0);

metricsData  = {Freq, Amp, DomStab};
metricsNames = {'Mean_Freq_Hz','Broadband_Amplitude','Dominant_Stability'};
metricsCN    = {'主频','宽带波幅','主导频率稳定性'};   % 表格中文标签

logBoth(fid, '输入文件: %s\n', inputXlsx);
logBoth(fid, '样本数 N = %d\n', height(T));
logBoth(fid, '设备分布:  GD(1)=%d  NGL(2)=%d\n', sum(Device==1), sum(Device==2));
logBoth(fid, '通道分布:  19ch=%d  32ch=%d\n', sum(Channel==19), sum(Channel==32));
logBoth(fid, '主导频率稳定性合并规则: 主频>8Hz用α稳定性(%d例), 主频<=8Hz用θ稳定性(%d例)\n', ...
    sum(useAlpha), sum(useTheta));

%% ========== 第一步: 设备/通道 与 各指标 相关性 ==========
logBoth(fid, '\n%s\n# 第一步: 设备/通道 与 各指标 是否相关 (Wilcoxon 秩和检验)\n%s\n', ...
    repmat('#',1,72), repmat('#',1,72));
logBoth(fid, '%-22s %14s %14s %12s %12s\n','指标','GD均值','NGL均值','p(设备)','p(通道)');

step1 = table('Size',[numel(metricsData) 6], ...
    'VariableTypes',{'string','double','double','double','double','double'}, ...
    'VariableNames',{'Metric','Mean_GD','Mean_NGL','p_Device','Mean_19ch','p_Channel'});

for i = 1:numel(metricsData)
    x = metricsData{i}; ok = ~isnan(x);
    a = x(ok & Device==1);  b = x(ok & Device==2);   p_dev = ranksum(a,b);
    c = x(ok & Channel==19); d = x(ok & Channel==32); p_ch  = ranksum(c,d);

    step1.Metric(i)=metricsNames{i};
    step1.Mean_GD(i)=mean(a); step1.Mean_NGL(i)=mean(b); step1.p_Device(i)=p_dev;
    step1.Mean_19ch(i)=mean(c); step1.p_Channel(i)=p_ch;

    m1 = ''; if p_dev<0.05, m1='*'; end
    m2 = ''; if p_ch <0.05, m2='*'; end
    logBoth(fid, '%-22s %14.2f %14.2f %10.3f%s %10.3f%s\n', ...
        metricsNames{i}, mean(a), mean(b), p_dev, pad1(m1), p_ch, pad1(m2));
end

%% ========== 第二步: 纳入协变量后效应量(OR,含95%CI)变化 ==========
logBoth(fid, '\n%s\n# 第二步: 加入 Device+Channel 协变量后, 标准化效应量(OR,95%%CI)变化\n%s\n', ...
    repmat('#',1,72), repmat('#',1,72));
logBoth(fid, '%-20s %20s %20s %9s\n','指标','粗OR(95%CI)','校正OR(95%CI)','OR变化%');

step3 = table('Size',[numel(metricsData) 8], ...
    'VariableTypes',{'string','double','double','double','double','double','double','double'}, ...
    'VariableNames',{'Metric','OR_crude','CIl_crude','CIu_crude','OR_adj','CIl_adj','CIu_adj','OR_change_pct'});

Dev = categorical(Device);
Ch  = categorical(Channel);

for i = 1:numel(metricsData)
    x = metricsData{i};
    ok = ~isnan(x) & ~isnan(GoodOutcome);
    z  = (x - mean(x(ok),'omitnan')) ./ std(x(ok),'omitnan');

    % 粗模型
    Tc = table(GoodOutcome(ok), z(ok), 'VariableNames',{'y','z'});
    mc = fitglm(Tc, 'y ~ z', 'Distribution','binomial');
    [orc, cil_c, ciu_c] = getOR_CI(mc, 'z');

    % 校正模型
    Ta = table(GoodOutcome(ok), z(ok), Dev(ok), Ch(ok), ...
               'VariableNames',{'y','z','Device','Channel'});
    ma = fitglm(Ta, 'y ~ z + Device + Channel', 'Distribution','binomial');
    [ora, cil_a, ciu_a] = getOR_CI(ma, 'z');

    chg = (ora-orc)/orc*100;
    step3.Metric(i)=metricsNames{i};
    step3.OR_crude(i)=orc; step3.CIl_crude(i)=cil_c; step3.CIu_crude(i)=ciu_c;
    step3.OR_adj(i)=ora;   step3.CIl_adj(i)=cil_a;   step3.CIu_adj(i)=ciu_a;
    step3.OR_change_pct(i)=chg;

    logBoth(fid, '%-20s %8.2f(%.2f-%.2f) %8.2f(%.2f-%.2f) %+8.1f%%\n', ...
        metricsNames{i}, orc,cil_c,ciu_c, ora,cil_a,ciu_a, chg);
end
logBoth(fid, '\n判读: |OR变化| < 10%% 通常视为效应稳健、无实质混杂\n');

%% ========== 构建可投稿的稳健性汇总表 (第一步+第二步合并) ==========
% 列: 指标 | 与设备关联P | 与通道关联P | 粗OR(95%CI) | 校正OR(95%CI) | OR变化%
nM = numel(metricsData);
SummaryTable = table('Size',[nM 6], ...
    'VariableTypes',{'string','string','string','string','string','string'}, ...
    'VariableNames',{'EEG_Metric','P_Device','P_Channel','OR_crude_95CI','OR_adjusted_95CI','OR_change_pct'});

for i = 1:nM
    SummaryTable.EEG_Metric(i)       = sprintf('%s (%s)', metricsCN{i}, metricsNames{i});
    SummaryTable.P_Device(i)         = fmtP(step1.p_Device(i));
    SummaryTable.P_Channel(i)        = fmtP(step1.p_Channel(i));
    SummaryTable.OR_crude_95CI(i)    = sprintf('%.2f (%.2f-%.2f)', step3.OR_crude(i), step3.CIl_crude(i), step3.CIu_crude(i));
    SummaryTable.OR_adjusted_95CI(i) = sprintf('%.2f (%.2f-%.2f)', step3.OR_adj(i),   step3.CIl_adj(i),   step3.CIu_adj(i));
    SummaryTable.OR_change_pct(i)    = sprintf('%+.1f%%', step3.OR_change_pct(i));
end

% 屏幕预览汇总表
logBoth(fid, '\n%s\n# 稳健性汇总表 (可投稿格式)\n%s\n', repmat('=',1,72), repmat('=',1,72));
disp(SummaryTable);
% 同时写入报告
tmp = evalc('disp(SummaryTable)');
fprintf(fid, '%s\n', tmp);

%% ========== 导出 ==========
outXlsx = fullfile(outputDir, 'DeviceChannel_Robustness_results.xlsx');
writetable(step1, outXlsx, 'Sheet','Step1_Correlation');
writetable(step3, outXlsx, 'Sheet','Step2_EffectSize');

summaryXlsx = fullfile(outputDir, 'Robustness_SummaryTable.xlsx');
writetable(SummaryTable, summaryXlsx, 'Sheet','Robustness_Summary');

logBoth(fid, '\n结果已导出:\n  报告: %s\n  分步结果: %s\n  汇总表: %s\n', logFile, outXlsx, summaryXlsx);
logBoth(fid, '\n汇总表脚注建议:\n');
logBoth(fid, '  a. Wilcoxon 秩和检验\n');
logBoth(fid, '  b. 校正模型纳入设备类型与通道数作为协变量\n');
fclose(fid);


%% ===================== 局部函数 (脚本末尾) =====================
function logBoth(fid, varargin)
    fprintf(varargin{:});
    fprintf(fid, varargin{:});
end

function s = pad1(s)
    if isempty(s), s = ' '; end
end

function s = fmtP(p)
    % p值格式: <0.001特殊处理, 否则三位小数
    if p < 0.001
        s = "<0.001";
    else
        s = string(sprintf('%.3f', p));
    end
end

function [OR, cil, ciu] = getOR_CI(mdl, term)
    idx  = strcmp(mdl.Coefficients.Properties.RowNames, term);
    beta = mdl.Coefficients.Estimate(idx);
    OR   = exp(beta);
    ci   = coefCI(mdl);          % 默认95%置信区间(对数尺度)
    rows = find(idx);
    cil  = exp(ci(rows,1));
    ciu  = exp(ci(rows,2));
end

