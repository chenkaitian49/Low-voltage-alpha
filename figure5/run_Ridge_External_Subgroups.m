function run_Ridge_External_Subgroups
% 公共函数位于 figure4，模型文件来自第一步的输出目录。
% 第一步产生的 ridge_models.mat 与 ridge_validation.mat 须在同一结果目录。
% 三模型均输出总体和亚组表。原四联图只绘制 Joint 的两队列结果。
% MATLAB R2020a+，Statistics and Machine Learning Toolbox。
%% 输入和输出绝对路径
root='F:\EEG\脑电分析代码\低波幅快频率代码\代码汇总\figure4';
MODEL_DIR='F:\EEG\LowVoltageResearch\OutputResult\V3\3模型对比\3model_revise';
DEV_XLSX='F:\EEG\脑电分析代码\低波幅快频率代码\代码汇总\合并结果_v4_filled.xlsx';
TEST_XLSX='F:\EEG\脑电分析代码\低波幅快频率代码\代码汇总\测试集结果.xlsx';
OUTPUT_DIR='F:\EEG\LowVoltageResearch\OutputResult\V3\3模型对比\分亚组比较';
AGE_CUTOFF_MODE = 'development_median';  % 可选：'development_median' 或数值
DURATION_CUTOFF_MODE = 'development_median'; % 可选：'development_median' 或数值
REFERENCE_VALUE = NaN;                  % 设为 NaN 可取消竖向参考线
CI_LEVEL = 0.95;
BOOTSTRAP_N = 2000;                    % bootstrap 重采样次数
BOOTSTRAP_SEED = 20260723;             % 固定随机种子，保证结果可重复

% 绘图样式
COLOR_DEV  = [148 206 229]/255;   % #94cee5 蓝  
COLOR_TEST = [233/255, 162/255, 163/255];  % #e9a2a3  红 
COLOR_IMPROVED = [182 208 147]/255;       % #b6d093 有改善：绿色
COLOR_NOT_IMPROVED = [205 205 205]/255;   % 无改善：灰色
DEV_COHORT_LABEL = 'Joint Ridge - Tiantan';
TEST_COHORT_LABEL = 'Joint Ridge - Fengtai (external validation)';
FONT_NAME = 'Arial';
FONT_SIZE = 10;
LINE_WIDTH = 1.25;
Y_OFFSET = 0.20;          % 增大两个队列结果的上下间距
MARKER_SIZE = 7;
COMPOSITION_BAR_WIDTH = 0.50; % 加高患者结局构成的堆叠条
CAP_HALF_HEIGHT = 0.065;
assert(CI_LEVEL==.95,'Step 1 uses 95%% intervals.');
assert(BOOTSTRAP_N>=2 && BOOTSTRAP_N==floor(BOOTSTRAP_N));
prevRng=rng; resetRng=onCleanup(@()rng(prevRng)); %#ok<NASGU>
if isfile(fullfile(root,'threeModelCommon_Ridge.m')), addpath(root); end
C=threeModelCommon_Ridge();
modelFile=fullfile(MODEL_DIR,'ridge_models.mat');
assert(isfile(modelFile),'Missing file: %s',modelFile);
valFile=fullfile(fileparts(modelFile),'ridge_validation.mat');
assert(isfile(valFile),'缺少同次建模输出的 ridge_validation.mat，请确认第一步已运行完成。');
[fits,A]=readFrozen(modelFile,valFile);
names=A.modelNames;
if A.N_BOOT~=2000, OUTPUT_DIR=fullfile(OUTPUT_DIR,sprintf('trial_B%d',A.N_BOOT)); end
assert(isfile(DEV_XLSX),'Missing file: %s',DEV_XLSX);
assert(isfile(TEST_XLSX),'Missing file: %s',TEST_XLSX);
assert(~strcmpi(DEV_XLSX,TEST_XLSX),'Development and validation cannot be the same file.');
if ~isfolder(OUTPUT_DIR), mkdir(OUTPUT_DIR); end
base=fullfile(OUTPUT_DIR,'Ridge_subgroup_performance');
OUTPUT_PNG=[base '.png']; OUTPUT_TIFF=[base '.tif']; OUTPUT_PDF=[base '.pdf'];
OUTPUT_FIG=[base '.fig']; OUTPUT_XLSX=[base '.xlsx'];

%% 只按第一步的特征顺序、标准化参数、系数及阈值计算概率和分类
Ddev=scoreCohort(C,readInputs(DEV_XLSX),fits);
checkDevelopment(Ddev,A);
Dtest=scoreCohort(C,readInputs(TEST_XLSX),fits);
if Dtest.n~=28 || sum(Dtest.y)~=6
    warning('外部队列与之前的 28 例、6 例有利结局不同，请检查输入。');
end
fprintf('Development n=%d, events=%d. External n=%d, events=%d.\n',Ddev.n,sum(Ddev.y),Dtest.n,sum(Dtest.y));
for m=1:3
    fprintf('%s: lambda %.8g, cutoff %.10f, AUC dev %.4f / corrected %.4f / external %.4f\n', ...
        names{m},fits{m}.lambda,fits{m}.cutoff,Ddev.values(m,1),A.corrected(m,1),Dtest.values(m,1));
end

%% 分界值仅在开发集中确定。病因保留原三分类用于描述性分层。
% 年龄分界值：只由开发集确定，然后固定应用于测试集
if isnumeric(AGE_CUTOFF_MODE)
    ageCutoff = double(AGE_CUTOFF_MODE);
elseif strcmpi(AGE_CUTOFF_MODE, 'development_median')
    ageCutoff = median(Ddev.age);
else
    error('AGE_CUTOFF_MODE 必须为 ''development_median'' 或一个数值。');
end

% 病程分界值：取开发集病程中位数并四舍五入为整数，然后固定应用于测试集。
if isnumeric(DURATION_CUTOFF_MODE)
    durationCutoff = round(double(DURATION_CUTOFF_MODE));
    durationCutoffSource = 'User-specified numeric value, rounded to integer';
elseif strcmpi(DURATION_CUTOFF_MODE, 'development_median')
    durationCutoff = round(median(Ddev.duration));
    durationCutoffSource = 'Rounded development-set median';
else
    error('DURATION_CUTOFF_MODE 必须为 ''development_median'' 或一个数值。');
end
%% ======================= 6. 定义临床亚组 ===========================
% 每一行：Section, Label, Variable, Operator, Cutoff/Code
ageLowLabel  = sprintf('< %s years',  formatNumber(ageCutoff));
ageHighLabel = sprintf('≥ %s years', formatNumber(ageCutoff));
durLowLabel  = sprintf('< %s months',  formatNumber(durationCutoff));
durHighLabel = sprintf('≥ %s months', formatNumber(durationCutoff));

defs = {
    'Initial diagnosis', 'UWS',                'preDiag',  'eq', 1;
    'Initial diagnosis', 'MCS-',               'preDiag',  'eq', 2;
    'Etiology',          'Traumatic',          'etiology', 'eq', 1;
    'Etiology',          'Stroke',             'etiology', 'eq', 2;
    'Etiology',          'Anoxia',              'etiology', 'eq', 3;
    'Age',               ageLowLabel,          'age',      'lt', ageCutoff;
    'Age',               ageHighLabel,         'age',      'ge', ageCutoff;
    'Disease duration',  durLowLabel,          'duration', 'lt', durationCutoff;
    'Disease duration',  durHighLabel,         'duration', 'ge', durationCutoff;
    };
assert(isfinite(ageCutoff) && isfinite(durationCutoff));
ageSource='Development median';
if isnumeric(AGE_CUTOFF_MODE), ageSource='User-specified numeric value'; end
rng(BOOTSTRAP_SEED,'twister');
[Md,Bd]=subgroupResults(Ddev,defs,BOOTSTRAP_N,CI_LEVEL);
[Mt,Bt]=subgroupResults(Dtest,defs,BOOTSTRAP_N,CI_LEVEL);
[extA,extB,nValid,extCal]=fixedIntervals(Dtest,BOOTSTRAP_N,CI_LEVEL);
cohortNames={'Development','External validation'};
overallTable=overallResults(fits,A,Ddev,Dtest,Md,Mt,extA,extB,nValid,extCal,CI_LEVEL);
adjTable=correctionTable(A);
sub=cell(3,1); boot=cell(3,1);
for m=1:3
    T=buildResultTable(defs,Md(2:end,m),Mt(2:end,m),cohortNames{:});
    T=addvars(T,repmat(string(names{m}),height(T),1),'Before',1,'NewVariableNames','Model');
    sub{m}=T;
    T=buildBootstrapResultTable(defs,Md(:,m),Mt(:,m),Bd(:,m),Bt(:,m),cohortNames{:});
    T=addvars(T,repmat(string(names{m}),height(T),1),'Before',1,'NewVariableNames','Model');
    boot{m}=T;
end
cohortTable=table(cohortNames',[Ddev.flow(1);Dtest.flow(1)], ...
    [Ddev.nAfterBaselineExclusion;Dtest.nAfterBaselineExclusion], ...
    [Ddev.nAfterBaselineExclusion-Ddev.n;Dtest.nAfterBaselineExclusion-Dtest.n], ...
    [Ddev.n;Dtest.n],[sum(Ddev.y);sum(Dtest.y)],[sum(~Ddev.y);sum(~Dtest.y)], ...
    'VariableNames',{'Cohort','Raw_N','N_after_baseline_exclusion','Incomplete_eligible_N', ...
    'Complete_case_N','Outcome_positive_N','Outcome_negative_N'});
settings={
    'Model file',modelFile;
    'Internal validation file',valFile;
    'Development file',DEV_XLSX;
    'External file',TEST_XLSX;
    'Clinical variables','Age, Duration, preDiag, Anoxia (3 vs 1/2). No pre CRS-R';
    'EEG variables','Mean frequency, broadband amplitude, stability (alpha if >=8 Hz, otherwise delta-theta)';
    'Cohorts','Shared complete cases. Baseline 1/2. Favorable follow-up 3/4';
    'Thresholds','Frozen, probability >= cutoff. Full precision from MAT';
    'Age cutoff (years)',sprintf('%.10g',ageCutoff);
    'Age cutoff source',ageSource;
    'Duration cutoff (months)',sprintf('%.10g',durationCutoff);
    'Duration cutoff source',durationCutoffSource;
    'Etiology subgroups','1 Trauma, 2 Stroke, 3 Anoxia';
    'Training bootstrap',sprintf('%d refits from Step 1, no refitting here',A.N_BOOT);
    'Development intervals','AUC and Brier: fixed scores from Step 1. No CI assigned to corrected estimates';
    'External intervals',sprintf('AUC/Brier: patient bootstrap B=%d, seed 42, unstratified. Skip single-class AUC draws',BOOTSTRAP_N);
    'Classification intervals','95% Clopper-Pearson exact. NA for zero denominator';
    'Calibration','CITL fixes slope at 1. Calibration_intercept estimated with slope. HL bins: 5 dev / 4 external';
    'Calibration CI','95% percentile CI for jointly fitted intercept and slope only. Development: Step 1 appCI and ciValid (apparent, not optimism-corrected).';
    'External calibration CI',sprintf('B=%d patient draws with replacement, seed 42, unstratified, shared with AUC/Brier. Fixed predictions. Percentiles 2.5 and 97.5 of finite converged fits only.',BOOTSTRAP_N);
    'Calibration exclusions','External only. Mutually exclusive: single class, constant predictor, complete or quasi-complete separation, failed fit (singular, nonfinite or not converged within 100 iterations). Development reasons unavailable.';
    'Subgroup bootstrap',sprintf('Outcome-stratified, B=%d, seed %d, frozen predictions, shared draws',BOOTSTRAP_N,BOOTSTRAP_SEED);
    'Figure','Joint only. Mean +/- 1 bootstrap SD. Development apparent, external frozen';
    'Small subgroups','Exploratory. Zero SD does not imply certainty. See counts and exact intervals';
    'Missing values','NA = not estimable or not applicable'};
for m=1:3
    settings(end+1,:)={[names{m} ' cutoff'],sprintf('%.17g',fits{m}.cutoff)}; %#ok<AGROW>
    settings(end+1,:)={[names{m} ' lambda'],sprintf('%.17g',fits{m}.lambda)}; %#ok<AGROW>
end
settingsTable=cell2table(settings,'VariableNames',{'Setting','Value'});
% 完成全部工作表后才替换同名输出。原始脚本的结果文件不受影响。
tmpFile=[tempname(OUTPUT_DIR) '.xlsx'];
tmpClean=onCleanup(@()removeTemp(tmpFile)); %#ok<NASGU>
writeSheet(overallTable,tmpFile,'Overall_model_performance');
writeSheet(adjTable,tmpFile,'Development_correction');
writeSheet(vertcat(sub{:}),tmpFile,'Subgroup_metrics');
writeSheet(vertcat(boot{:}),tmpFile,'Bootstrap_mean_SD');
writeSheet(cohortTable,tmpFile,'Cohort_summary');
writeSheet(settingsTable,tmpFile,'Settings');
[ok,msg]=movefile(tmpFile,OUTPUT_XLSX,'f');
assert(ok,'Unable to save Excel results. Close the workbook and retry. %s',msg);
disp(overallTable(:,{'Cohort','Model','N','AUC','AUC_corrected','Sensitivity_report','Specificity_report','Brier_score'}));

%% 只有第 3 列（Joint）进入四联图。蓝色、粉色区分队列，不代表模型。
overallDev=Md(1,3); overallTest=Mt(1,3);
overallBootDev=Bd(1,3); overallBootTest=Bt(1,3);
Mdev=Md(2:end,3); Mtest=Mt(2:end,3);
Bdev=Bd(2:end,3); Btest=Bt(2:end,3);

%% ============== 8. 绘制 bootstrap 均值 ± SD 点线图 ===============
% 点表示 bootstrap 均值，水平线及两端端帽表示 ±1 bootstrap SD。
rowY = [15, 12, 11, 8.5, 7.5, 6.5, 4, 3, 0.5, -0.5];
plotLabels = [{''}; defs(:,2)];
BdevPlot = [overallBootDev; Bdev];
BtestPlot = [overallBootTest; Btest];
MdevPlot = [overallDev; Mdev];
MtestPlot = [overallTest; Mtest];
nPlotGroups = numel(BdevPlot);

sectionNames = {'Diagnosis','Etiology','Age','Duration'};
sectionY = [13.0, 9.5, 5.0, 1.5];
yLimits = [-1.25, 15.75];

metricMeanFields = {'sensitivityMean','specificityMean','accuracyMean'};
metricSDFields = {'sensitivitySD','specificitySD','accuracySD'};
metricLabels = {'Sensitivity','Specificity','Accuracy'};

% 前 3 个子图显示模型性能；第 4 个子图显示各组有/无改善的人数构成。
% 加宽画布，为每个性能子图右侧的 Mean 数值列留出空间。
fig = figure('Color','w', 'Units','centimeters', 'Position',[1, 2, 48, 21]);
tl = tiledlayout(fig, 1, 4, 'TileSpacing','none', 'Padding','compact');
% 顶部预留独立图例带；底部和左侧预留刻度及亚组标签空间。
tl.Units = 'normalized';
tl.Position = [0.065, 0.055, 0.93, 0.875];

for p = 1:3
    ax = nexttile(tl, p);
    hold(ax, 'on');
    ax.FontName = FONT_NAME;
    ax.FontSize = FONT_SIZE;
    ax.LineWidth = 0.8;
    ax.TickDir = 'out';
    ax.Box = 'off';
    ax.Layer = 'top';
    ax.YLim = yLimits;
    % 横轴从 0 开始，使纵轴与水平柱之间没有空隙。
    ax.XLim = [0, 1.22];
    ax.XTick = 0:0.2:1.0;
    drawLimitedBottomAxis(ax, 0:0.2:1.0, false, yLimits, ...
        FONT_NAME, FONT_SIZE);

    [yTickAscending, yTickOrder] = sort(double(rowY(:)), 'ascend');
    yTickLabels = plotLabels(yTickOrder);
    ax.TickLabelInterpreter = 'none';
    if p == 1
        % 亚组名称只在第一个性能面板显示，避免 3 个面板重复。
        set(ax, 'YTick', yTickAscending, 'YTickLabel', yTickLabels);
        text(ax, -0.065, rowY(1), 'Overall', ...
            'FontName',FONT_NAME, 'FontSize',FONT_SIZE, 'FontWeight','bold', ...
            'HorizontalAlignment','right', 'VerticalAlignment','middle', ...
            'Interpreter','none', 'Clipping','off');
    else
        set(ax, 'YTick', [], 'YTickLabel', {});
    end

    if isfinite(REFERENCE_VALUE)
        line(ax, [REFERENCE_VALUE REFERENCE_VALUE], yLimits, ...
            'Color',[0.45 0.70 0.88], 'LineStyle','--', 'LineWidth',1.0, ...
            'HandleVisibility','off');
    end
    devMean = arrayfun(@(x) x.(metricMeanFields{p}), BdevPlot);
    devSD = arrayfun(@(x) x.(metricSDFields{p}), BdevPlot);
    testMean = arrayfun(@(x) x.(metricMeanFields{p}), BtestPlot);
    testSD = arrayfun(@(x) x.(metricSDFields{p}), BtestPlot);

    % 点位为 bootstrap 均值；水平线及两端端帽表示 mean ± 1 bootstrap SD。
    for i = 1:nPlotGroups
        drawBootstrapSD(ax, devMean(i), devSD(i), rowY(i)+Y_OFFSET, ...
            COLOR_DEV, LINE_WIDTH, CAP_HALF_HEIGHT);
        drawBootstrapSD(ax, testMean(i), testSD(i), rowY(i)-Y_OFFSET, ...
            COLOR_TEST, LINE_WIDTH, CAP_HALF_HEIGHT);
        if ~isfinite(devMean(i))
            text(ax, 0.50, rowY(i)+Y_OFFSET, 'NA', 'Color',COLOR_DEV, ...
                'FontWeight','bold', 'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', 'FontSize',FONT_SIZE-1);
        end
        if ~isfinite(testMean(i))
            text(ax, 0.50, rowY(i)-Y_OFFSET, 'NA', 'Color',COLOR_TEST, ...
                'FontWeight','bold', 'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', 'FontSize',FONT_SIZE-1);
        end

        % 固定在每个子图右侧仅显示 bootstrap Mean；SD 仍由误差线表示。
        text(ax, 1.055, rowY(i)+Y_OFFSET, formatMean(devMean(i)), ...
            'Color',[0 0 0], 'FontName',FONT_NAME, 'FontSize',FONT_SIZE-1, ...
            'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
            'Interpreter','none', 'Clipping','on');
        text(ax, 1.055, rowY(i)-Y_OFFSET, formatMean(testMean(i)), ...
            'Color',[0 0 0], 'FontName',FONT_NAME, 'FontSize',FONT_SIZE-1, ...
            'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
            'Interpreter','none', 'Clipping','on');
    end

    % 均值标记最后绘制，确保圆点/三角形位于 SD 线之上。
    hDev = plot(ax, devMean, rowY+Y_OFFSET, 'o', ...
        'LineStyle','none', 'MarkerSize',MARKER_SIZE, ...
        'MarkerFaceColor',COLOR_DEV, 'MarkerEdgeColor',COLOR_DEV);
    hTest = plot(ax, testMean, rowY-Y_OFFSET, '^', ...
        'LineStyle','none', 'MarkerSize',MARKER_SIZE, ...
        'MarkerFaceColor',COLOR_TEST, 'MarkerEdgeColor',COLOR_TEST);


    text(ax, 1.055, 15.55, 'Mean', ...
        'FontName',FONT_NAME, 'FontSize',FONT_SIZE-1, 'FontWeight','bold', ...
        'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
        'Interpreter','none', 'Clipping','on');

    if p == 1
        % 第一个面板紧邻画布左边界，标题稍向右移以避免 Diagnosis 被裁切。
        sectionLabelX = -0.020;
        for s = 1:numel(sectionNames)
            text(ax, sectionLabelX, sectionY(s), sectionNames{s}, ...
                'FontName',FONT_NAME, 'FontSize',FONT_SIZE+0.5, 'FontWeight','bold', ...
                'HorizontalAlignment','right', 'VerticalAlignment','middle', ...
                'Interpreter','none', 'Clipping','off');
        end
    end

    % 指标小标题放在上方；数值刻度仍保留在横轴下方。
    title(ax, metricLabels{p}, ...
        'FontName',FONT_NAME, 'FontSize',FONT_SIZE+1, ...
        'FontWeight','bold', 'Interpreter','none');

end

%% ========== 8.1 各组总人数及有/无改善人数占比（最右侧） ==========
axComp = nexttile(tl, 4);
hold(axComp, 'on');
axComp.FontName = FONT_NAME;
axComp.FontSize = FONT_SIZE;
axComp.LineWidth = 0.8;
axComp.TickDir = 'out';
axComp.Box = 'off';
axComp.Layer = 'top';
axComp.YLim = yLimits;
% 横轴从 0 开始，使纵轴与堆叠条之间没有空隙。
axComp.XLim = [0, 1.46];
axComp.XTick = 0:0.2:1.0;
axComp.XTickLabel = arrayfun(@(x) sprintf('%d%%', round(100*x)), ...
    axComp.XTick, 'UniformOutput', false);
drawLimitedBottomAxis(axComp, 0:0.2:1.0, true, yLimits, ...
    FONT_NAME, FONT_SIZE);

% 与左图逐行对齐，省略重复的 Y 轴标签。
set(axComp, 'YTick', [], 'YTickLabel', {});
axComp.TickLabelInterpreter = 'none';

text(axComp, 1.025, 15.55, 'Number', ...
    'FontName',FONT_NAME, 'FontSize',FONT_SIZE-1, 'FontWeight','bold', ...
    'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
    'Interpreter','none', 'Clipping','on');

devN = arrayfun(@(x) x.n, MdevPlot);
testN = arrayfun(@(x) x.n, MtestPlot);
devImprovedN = arrayfun(@(x) x.positiveN, MdevPlot);
testImprovedN = arrayfun(@(x) x.positiveN, MtestPlot);

devImprovedProp = safeProportion(devImprovedN, devN);
testImprovedProp = safeProportion(testImprovedN, testN);
devNotImprovedProp = safeProportion(devN-devImprovedN, devN);
testNotImprovedProp = safeProportion(testN-testImprovedN, testN);

% 将开发集/测试集交错排列，使其与左侧 3 个性能子图中的上下顺序一致。
compositionY = reshape([rowY+Y_OFFSET; rowY-Y_OFFSET], 1, []);
improvedProp = reshape([devImprovedProp(:)'; testImprovedProp(:)'], 1, []);
notImprovedProp = reshape([devNotImprovedProp(:)'; testNotImprovedProp(:)'], 1, []);
totalN = reshape([devN(:)'; testN(:)'], 1, []);

hComposition = barh(axComp, compositionY, ...
    [improvedProp(:), notImprovedProp(:)], 'stacked', ...
    'BarWidth',COMPOSITION_BAR_WIDTH, ...
    'EdgeColor','none');
hComposition(1).FaceColor = COLOR_IMPROVED;
hComposition(2).FaceColor = COLOR_NOT_IMPROVED;

for i = 1:numel(compositionY)
    if totalN(i) <= 0
        text(axComp, 0.50, compositionY(i), 'NA', ...
            'Color',[0.35 0.35 0.35], 'FontWeight','bold', ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'FontSize',FONT_SIZE-1);
        text(axComp, 1.025, compositionY(i), '0 (0/0)', ...
            'FontName',FONT_NAME, 'FontSize',FONT_SIZE-1, ...
            'HorizontalAlignment','left', 'VerticalAlignment','middle');
        continue;
    end

    improvedCount = round(improvedProp(i) * totalN(i));
    notImprovedCount = totalN(i) - improvedCount;
    text(axComp, 1.025, compositionY(i), ...
        sprintf('%d (%d/%d)', totalN(i), improvedCount, notImprovedCount), ...
        'FontName',FONT_NAME, 'FontSize',FONT_SIZE-1, ...
        'HorizontalAlignment','left', 'VerticalAlignment','middle', ...
        'Interpreter','none', 'Clipping','on');
end

title(axComp, 'Patient proportion', ...
    'FontName',FONT_NAME, 'FontSize',FONT_SIZE+1, ...
    'FontWeight','bold', 'Interpreter','none');

% 使用覆盖整张 figure 的透明坐标层创建统一图例，使其按四联图整体居中。
legendAxes = axes(fig, 'Position',[0 0 1 1], 'Visible','off', ...
    'Color','none', 'HitTest','off', 'HandleVisibility','off');
hold(legendAxes, 'on');
hDevLegend = plot(legendAxes, NaN, NaN, 'o', ...
    'LineStyle','none', 'MarkerSize',MARKER_SIZE, ...
    'MarkerFaceColor',COLOR_DEV, 'MarkerEdgeColor',COLOR_DEV);
hTestLegend = plot(legendAxes, NaN, NaN, '^', ...
    'LineStyle','none', 'MarkerSize',MARKER_SIZE, ...
    'MarkerFaceColor',COLOR_TEST, 'MarkerEdgeColor',COLOR_TEST);
hImprovedLegend = plot(legendAxes, NaN, NaN, 's', ...
    'LineStyle','none', 'MarkerSize',MARKER_SIZE+1, ...
    'MarkerFaceColor',COLOR_IMPROVED, 'MarkerEdgeColor',COLOR_IMPROVED);
hNotImprovedLegend = plot(legendAxes, NaN, NaN, 's', ...
    'LineStyle','none', 'MarkerSize',MARKER_SIZE+1, ...
    'MarkerFaceColor',COLOR_NOT_IMPROVED, 'MarkerEdgeColor',COLOR_NOT_IMPROVED);
lgd = legend(legendAxes, ...
    [hDevLegend hTestLegend hImprovedLegend hNotImprovedLegend], ...
    {DEV_COHORT_LABEL, TEST_COHORT_LABEL, 'Favorable outcome', 'Unfavorable outcome'}, ...
    'Location','north', 'Orientation','horizontal', ...
    'Box','off', 'Interpreter','none', 'FontName',FONT_NAME, ...
    'FontSize',FONT_SIZE);
try
    lgd.ItemTokenSize = [18, 10];
catch
    % 较旧 MATLAB 版本可能不支持 ItemTokenSize。
end

drawnow;
% 解除自动 Location 布局后，以整张 figure 的中心（x=0.5）固定图例。
lgd.Units = 'normalized';
lgd.Location = 'none';
legendPosition = lgd.Position;
legendPosition(1) = 0.5 - legendPosition(3)/2;
% 将图例顶部固定在 figure 的 99.5% 高度，避免与各面板小标题重叠。
legendPosition(2) = 0.995 - legendPosition(4);
lgd.Position = legendPosition;

%% =========================== 9. 导出图片 ============================
savefig(fig, OUTPUT_FIG);

% 优先使用 exportgraphics；旧版 MATLAB 自动回退至 print
try
    exportgraphics(fig, OUTPUT_PNG,  'Resolution',600);
    exportgraphics(fig, OUTPUT_TIFF, 'Resolution',600);
    exportgraphics(fig, OUTPUT_PDF,  'ContentType','vector');
catch ME
    warning('exportgraphics 失败，改用 print 导出：%s', ME.message);
    set(fig, 'PaperPositionMode','auto');
    print(fig, OUTPUT_PNG,  '-dpng',  '-r600');
    print(fig, OUTPUT_TIFF, '-dtiff', '-r600');
    print(fig, OUTPUT_PDF,  '-dpdf',  '-painters');
end

fprintf('结果已输出至：%s%s', OUTPUT_DIR, newline);
fprintf('Figure: %s%s', OUTPUT_PNG, newline);
fprintf('Metrics: %s%s\n', OUTPUT_XLSX, newline);

end

function [fits,A]=readFrozen(modelFile,valFile)
% Only values exported by run_ModelEvaluation_Ridge.m. No fitting here.
S=load(modelFile,'fits','spec','modelNames');
A=load(valFile,'modelNames','metricNames','app','corrected','avgDiff','valid','cuts','ciA','ciB','N_BOOT','appCI','ciValid');
assert(isfield(A,'appCI') && isfield(A,'ciValid') && ...
    isequal(size(A.appCI),[3 5 2]) && isequal(size(A.ciValid),[3 5]), ...
    'Missing or incompatible Step 1 appCI/ciValid. Regenerate ridge_validation.mat with Step 1.');
names={'Clinical','EEG','Joint'};
assert(isequal(S.modelNames,names) && isequal(A.modelNames,names) && numel(S.fits)==3, ...
    'Expected Clinical, EEG, Joint in this order. Select the two files from the same Ridge run.');
sp=S.spec;
assert(sp.anoxiaCode==3 && isequal(sp.nonAnoxiaCodes(:)',[1 2]) && ...
    isequal(sp.eligiblePreCodes(:)',[1 2]) && isequal(sp.positivePostCodes(:)',[3 4]) && ...
    sp.bandBoundaryHz==8,'The frozen feature/endpoint definition does not match scheme 2+4.');
metrics={'AUC','Brier','CITL','CalibrationSlope','CalibrationIntercept','Sensitivity','Specificity','Accuracy'};
assert(isequal(A.metricNames,metrics) && isequal(size(A.corrected),[3 8]) && ...
    isequal(size(A.app),[3 8]) && isequal(size(A.valid),[3 8]) && ...
    isequal(size(A.ciA),[3 2]) && isequal(size(A.ciB),[3 2]),'Unexpected ridge_validation.mat layout.');
assert(all(A.valid(:,1)==A.N_BOOT),'Incomplete Step 1 bootstrap results.');
if A.N_BOOT~=2000
    warning('Step 1 used %d bootstraps. Use B=2000 for final reporting.',A.N_BOOT);
end
assert(isequaln(A.app-A.avgDiff,A.corrected),'Invalid optimism correction in validation file.');
fits=S.fits;
for m=1:3
    f=fits{m}; k=numel(f.features);
    assert(strcmp(f.name,names{m}) && isequal(size(f.beta),[k+1 1]) && ...
        isequal(size(f.mu),[1 k]) && isequal(size(f.sg),[1 k]) && all(f.sg>0) && ...
        all(isfinite([f.mu f.sg f.beta(:)'])) && isscalar(f.lambda) && ...
        isfinite(f.lambda) && f.lambda>0 && isscalar(f.cutoff) && isfinite(f.cutoff) && ...
        f.cutoff>=0 && f.cutoff<=1 && f.cutoff==A.cuts(m), ...
        'Invalid parameters or inconsistent model files for %s.',names{m});
end
A.spec=sp;
end

function D=scoreCohort(C,V,fits)
% Preserve raw etiology for stratification. Only Anoxia enters the two clinical designs.
D=C.buildDesign(V);
stab=V(:,9); hi=V(:,6)>=8; stab(hi)=V(hi,8);
keep=ismember(V(:,2),[1 2]) & all(isfinite([V(:,1:7),stab]),2);
D.keepRows=find(keep);
D.etiology=V(keep,4); D.age=V(keep,3); D.duration=V(keep,5); D.preDiag=V(keep,2);
D.n=numel(D.y); D.nAfterBaselineExclusion=sum(ismember(V(:,2),[1 2]));
assert(isequal(D.X{1},[D.age,D.duration,D.preDiag,double(D.etiology==3)]) && ...
    isequal(D.X{2},[V(keep,6:7),stab(keep)]) && isequal(D.X{3},[D.X{1} D.X{2}]) && ...
    isequal(D.y,double(V(keep,1)>=3)), 'Cohort filtering or feature mapping mismatch.');
D.P=zeros(D.n,3); D.pred=false(D.n,3); D.values=nan(3,8);
for m=1:3
    f=fits{m};
    assert(isequal(f.features(:),D.names{m}(:)), 'Unexpected feature order: %s.',f.name);
    p=C.predictRidge(f,D.X{m});
    assert(all(isfinite(p) & p>=0 & p<=1),'Invalid probability: %s.',f.name);
    D.P(:,m)=p;
    D.pred(:,m)=p>=f.cutoff;
    % Estimate calibration diagnostics only. Never select a cut point in this cohort.
    D.values(m,:)=fixedPerformance(p,D.y,D.pred(:,m));
end
end

function v=fixedPerformance(p,y,pred)
% Returns AUC, Brier, CITL, free slope/intercept, sensitivity, specificity, accuracy.
pos=y==1; neg=~pos;
lp=calibrationLogit(p);
citl=fzero(@(a)sum(1./(1+exp(-lp-a)))-sum(y),[-100 100]);
[intercept,slope]=fitCalibration(lp,y);
if ~isfinite(slope), warning('Calibration slope is not estimable. Reported as NA.'); end
v=[rankAUC(p,y),mean((p-y).^2),citl,slope,intercept,mean(pred(pos)),mean(~pred(neg)),mean(pred==pos)];
end

function a=rankAUC(p,y)
% Pairwise concordance with half credit for ties.
u=p(y==1)-p(y==0)';
if isempty(u), a=NaN; else, a=mean(double(u(:)>0)+.5*double(u(:)==0)); end
end

function checkDevelopment(D,A)
assert(D.n==A.spec.n && sum(D.y)==A.spec.events,'Development sample count differs from training.');
diffs=abs(D.values-A.app);
assert(all(isfinite(diffs(:))) && max(max(diffs(:,[1 2 6 7 8])))<1e-8 && ...
    max(max(diffs(:,3:5)))<1e-5, ...
    'Development results differ from Step 1. Verify the workbook, column coding, model and validation files.');
end

function [intercept,slope,status]=fitCalibration(lp,y)
% Joint unpenalized logistic calibration. Status 1 means a finite converged fit.
pos=y==1; neg=~pos;
intercept=NaN; slope=NaN;
if ~any(pos) || ~any(neg), status=2; return; end
if max(lp)==min(lp), status=5; return; end
% For a single predictor, disjoint or just touching class ranges imply separation.
overlap=min(max(lp(pos))-min(lp(neg)),max(lp(neg))-min(lp(pos)));
if overlap<0, status=3; return; end
if overlap==0, status=4; return; end
status=6;
% Standardized 2-column calibration equation. It never updates predictions.
L=[ones(size(y)),(lp-mean(lp))/std(lp)];
b=[log(sum(pos)/sum(neg));0];
for k=1:100
    q=1./(1+exp(-L*b));
    H=L'*(L.*(q.*(1-q)));
    if rcond(H)<1e-13, break; end
    step=H\(L'*(y-q));
    if any(~isfinite(step)), break; end
    if max(abs(step))<1e-10
        slope=b(2)/std(lp); intercept=b(1)-slope*mean(lp);
        break
    end
    b=b+step/max(1,max(abs(step))/2);
end
if isfinite(intercept) && isfinite(slope)
    status=1;
else
    intercept=NaN; slope=NaN;
end
end

function lp=calibrationLogit(p)
lp=log(min(max(p,1e-6),1-1e-6)./min(max(1-p,1e-6),1-1e-6));
end

function [ciA,ciB,nValid,cal]=fixedIntervals(D,nBoot,level)
% Original external AUC protocol: sample patients with replacement, fixed predictions.
% Share indices across models. Single-class draws have no AUC, but Brier is defined.
rng(42,'twister');
a=nan(nBoot,3); b=nan(nBoot,3);
lp=calibrationLogit(D.P);
draws=nan(nBoot,2,3);
cal.count=zeros(3,6);
cal.ci=nan(3,2,2); % model x [intercept slope] x [lower upper]
for j=1:nBoot
    ii=randi(D.n,D.n,1); yy=D.y(ii);
    b(j,:)=mean((D.P(ii,:)-yy).^2,1);
    for m=1:3
        [alpha,beta,status]=fitCalibration(lp(ii,m),yy);
        cal.count(m,status)=cal.count(m,status)+1;
        if status==1, draws(j,:,m)=[alpha beta]; end
    end
    if any(yy) && any(~yy)
        for m=1:3, a(j,m)=rankAUC(D.P(ii,m),yy); end
    end
end
ok=all(isfinite(a),2); nValid=sum(ok); q=[(1-level)/2 (1+level)/2];
ciA=nan(3,2);
if nValid>0, ciA=quantile(a(ok,:),q,1)'; end
ciB=quantile(b,q,1)';
for m=1:3
    good=all(isfinite(draws(:,:,m)),2);
    assert(sum(good)==cal.count(m,1) && sum(cal.count(m,:))==nBoot);
    if sum(good)>=2 && all(isfinite(D.values(m,4:5)))
        cal.ci(m,:,:)=reshape(quantile(draws(good,:,m),q,1)',1,2,2);
    end
    fprintf('External calibration model %d: valid %d, single class %d, complete %d, quasi %d, constant %d, failed %d\n',m,cal.count(m,:));
end
end

function [M,B]=subgroupResults(D,defs,nBoot,level)
% Row 1 is Overall. Each subsequent row is one of the original nine subgroups.
n=size(defs,1)+1;
M=repmat(emptyMetricStruct(),n,3);
B=repmat(emptyBootstrapMetricStruct(),n,3);
for i=1:n
    use=true(D.n,1);
    if i>1, use=buildMask(D,defs{i-1,3},defs{i-1,4},defs{i-1,5}); end
    y=D.y(use); pred=D.pred(use,:);
    % Identical patient draws across all three models. A missing denominator remains NA.
    np=sum(y); nn=numel(y)-np;
    ip=[]; ineg=[];
    if np>0, ip=randi(np,np,nBoot); end
    if nn>0, ineg=randi(nn,nn,nBoot); end
    for m=1:3
        M(i,m)=calculateMetrics(y,pred(:,m),level);
        t=emptyBootstrapMetricStruct();
        t.nBoot=nBoot; t.n=numel(y); t.positiveN=np; t.negativeN=nn;
        tp=zeros(1,nBoot); tn=tp;
        if np>0
            s=pred(y==1,m);
            tp=sum(reshape(s(ip(:)),np,nBoot),1);
            t.sensitivityMean=mean(tp/np); t.sensitivitySD=std(tp/np);
        end
        if nn>0
            s=~pred(y==0,m);
            tn=sum(reshape(s(ineg(:)),nn,nBoot),1);
            t.specificityMean=mean(tn/nn); t.specificitySD=std(tn/nn);
        end
        if t.n>0
            t.accuracyMean=mean((tp+tn)/t.n); t.accuracySD=std((tp+tn)/t.n);
        end
        B(i,m)=t;
    end
end
for key={'preDiag','etiology','age','duration'}
    ix=1+find(strcmp(defs(:,3),key{1}));
    for m=1:3
        for field={'n','tp','tn','fp','fn'}
            assert(sum([M(ix,m).(field{1})])==M(1,m).(field{1}),'Subgroup counts do not sum to Overall.');
        end
    end
end
end

function removeTemp(path)
if isfile(path), delete(path); end
end

function writeSheet(T,path,sheet)
out=[T.Properties.VariableNames;table2cell(T)];
for j=1:numel(out)
    if isnumeric(out{j}) && isscalar(out{j}) && ~isfinite(out{j})
        out{j}='NA';
    elseif isstring(out{j})
        out{j}=char(out{j});
    end
end
writecell(out,path,'Sheet',sheet);
end

function V=readInputs(file)
% Same order as threeModelCommon_Ridge.buildDesign. No pre-CRS-R dependency.
headers={'post Diagnosis ( VS=1 MCS-=2 MCS+=3 EMCS=4)', ...
    'pre Diagnosis ( VS=1 MCS-=2 MCS+=3 EMCS=4)','Age', ...
    'Etiology (trauma=1 stroke=2 ischemia=3)','Duration','Mean_Freq_Hz', ...
    'Broadband_Amplitude_Mean','Alpha_Stability','DeltaTheta_Stability'};
T=readtable(file,'Sheet',1,'PreserveVariableNames',true);
V=nan(height(T),numel(headers));
for k=1:numel(headers)
    name=resolveTableVariableName(T,headers{k});
    assert(~isempty(name),'Missing column in %s: %s',file,headers{k});
    a=T.(name);
    if ~isnumeric(a) && ~islogical(a)
        s=strtrim(string(a)); a=str2double(s);
        bad=isnan(a) & ~ismissing(s) & ~ismember(lower(s),["","na","n/a","nan","<missing>"]);
        assert(~any(bad),'Nonnumeric values in %s: %s',file,name);
    end
    V(:,k)=double(a);
end
end

function T=correctionTable(A)
rows=cell(24,6);
for m=1:3
    for j=1:8
        rows((m-1)*8+j,:)={A.modelNames{m},A.metricNames{j},A.app(m,j),A.avgDiff(m,j),A.corrected(m,j),A.valid(m,j)};
    end
end
T=cell2table(rows,'VariableNames',{'Model','Metric','Apparent','MeanOptimism','OptimismCorrected','ValidBootstraps'});
end

function T=overallResults(fits,A,Ddev,Dtest,Md,Mt,extA,extB,nValid,extCal,level)
names={'Cohort','Model','N','Outcome_positive_N','Outcome_negative_N','Lambda','Cutoff', ...
    'AUC','AUC_CI_Lower','AUC_CI_Upper','AUC_valid_bootstrap_N','AUC_corrected', ...
    'Sensitivity','Sensitivity_Num','Sensitivity_Den','Sensitivity_CI_Lower','Sensitivity_CI_Upper','Sensitivity_corrected', ...
    'Specificity','Specificity_Num','Specificity_Den','Specificity_CI_Lower','Specificity_CI_Upper','Specificity_corrected', ...
    'Accuracy','Accuracy_Num','Accuracy_Den','Accuracy_CI_Lower','Accuracy_CI_Upper','Accuracy_corrected', ...
    'Youden','TP','TN','FP','FN','Brier_score','Brier_CI_Lower','Brier_CI_Upper','Brier_corrected', ...
    'CITL','CITL_corrected','Calibration_intercept','Calibration_intercept_corrected', ...
    'Calibration_slope','Calibration_slope_corrected','HL_bins','Hosmer_Lemeshow_P', ...
    'Evaluation','Classification_CI_method','Sensitivity_report','Specificity_report','Accuracy_report','AUC_report', ...
    'Calibration_intercept_CI_Lower','Calibration_intercept_CI_Upper', ...
    'Calibration_slope_CI_Lower','Calibration_slope_CI_Upper', ...
    'Calibration_intercept_valid_bootstrap_N','Calibration_slope_valid_bootstrap_N', ...
    'Calibration_single_class_N','Calibration_complete_separation_N', ...
    'Calibration_quasi_separation_N','Calibration_constant_predictor_N','Calibration_failed_fit_N'};
rows=cell(6,numel(names));
for c=1:2
    if c==1
        D=Ddev; MM=Md; aCI=A.ciA; bCI=A.ciB; valid=A.N_BOOT; adj=A.corrected;
        label='Development'; kind='Apparent + internal correction in dedicated columns'; bins=5;
    else
        D=Dtest; MM=Mt; aCI=extA; bCI=extB; valid=nValid; adj=nan(3,8);
        label='External validation'; kind='Fixed model and cutoff'; bins=4;
    end
    for m=1:3
        d=MM(1,m); v=D.values(m,:); h=hlTest(D.P(:,m),D.y,bins);
        if c==1
            % Step 1 metric order: slope 4, intercept 5.
            calCI=reshape(A.appCI(m,[5 4],:),2,2);
            counts=[A.ciValid(m,[5 4]) nan(1,5)];
        else
            calCI=reshape(extCal.ci(m,:,:),2,2);
            counts=extCal.count(m,[1 1 2:6]);
        end
        countCells=num2cell(counts);
        rows((c-1)*3+m,:)={label,fits{m}.name,d.n,d.positiveN,d.negativeN,fits{m}.lambda,fits{m}.cutoff, ...
            v(1),aCI(m,1),aCI(m,2),valid,adj(m,1), ...
            d.sensitivity,d.tp,d.positiveN,d.sensitivityL,d.sensitivityU,adj(m,6), ...
            d.specificity,d.tn,d.negativeN,d.specificityL,d.specificityU,adj(m,7), ...
            d.accuracy,d.tp+d.tn,d.n,d.accuracyL,d.accuracyU,adj(m,8), ...
            d.sensitivity+d.specificity-1,d.tp,d.tn,d.fp,d.fn,v(2),bCI(m,1),bCI(m,2),adj(m,2), ...
            v(3),adj(m,3),v(5),adj(m,5),v(4),adj(m,4),bins,h,kind,'Clopper-Pearson exact', ...
            metricReport(d.tp,d.positiveN,d.sensitivity,d.sensitivityL,d.sensitivityU,level), ...
            metricReport(d.tn,d.negativeN,d.specificity,d.specificityL,d.specificityU,level), ...
            metricReport(d.tp+d.tn,d.n,d.accuracy,d.accuracyL,d.accuracyU,level), ...
            sprintf('%.3f (%.3f-%.3f)',v(1),aCI(m,1),aCI(m,2)), ...
            calCI(1,1),calCI(1,2),calCI(2,1),calCI(2,2),countCells{:}};
    end
end
T=cell2table(rows,'VariableNames',names);
end

function hlP=hlTest(p,y,g)
hlP=NaN;
[ps,ord]=sort(p); ys=y(ord);
edges=quantile(ps,linspace(0,1,g+1));
edges(1)=edges(1)-1e-9; edges(end)=edges(end)+1e-9;
HL=0; used=0;
for i=1:g
    mask=ps>edges(i)&ps<=edges(i+1);
    n=sum(mask);
    if n==0; continue; end
    obs=sum(ys(mask)); expected=sum(ps(mask));
    if expected<=0 || expected>=n; continue; end
    HL=HL+(obs-expected)^2/(expected*(1-expected/n));
    used=used+1;
end
if used>2
    hlP=gammainc(HL/2,(used-2)/2,'upper');
end
end

function actualName = resolveTableVariableName(T, requestedName)
%RESOLVETABLEVARIABLENAME 将模型中记录的原始列名映射到当前表变量名。

actualName = '';
requestedName = char(requestedName);
variableNames = T.Properties.VariableNames;

% 1) 实际变量名完全一致。
idx = find(strcmp(variableNames, requestedName), 1);
if ~isempty(idx)
    actualName = variableNames{idx};
    return;
end

% 2) 忽略大小写匹配。
idx = find(strcmpi(variableNames, requestedName), 1);
if ~isempty(idx)
    actualName = variableNames{idx};
    return;
end

% 3) 旧版 readtable 常将原始 Excel 表头保存在 VariableDescriptions。
try
    descriptions = T.Properties.VariableDescriptions;
catch
    descriptions = {};
end
if iscell(descriptions) && numel(descriptions) == numel(variableNames)
    idx = find(strcmp(descriptions, requestedName), 1);
    if isempty(idx)
        idx = find(strcmpi(descriptions, requestedName), 1);
    end
    if ~isempty(idx)
        actualName = variableNames{idx};
        return;
    end
end

% 4) 按 MATLAB 的合法变量名转换规则匹配。
try
    validRequestedName = matlab.lang.makeValidName(requestedName);
    idx = find(strcmp(variableNames, validRequestedName), 1);
    if isempty(idx)
        idx = find(strcmpi(variableNames, validRequestedName), 1);
    end
    if ~isempty(idx)
        actualName = variableNames{idx};
        return;
    end
catch
end

% 5) 最后进行宽松规范化匹配（去除空格、下划线及常见标点）。
normalizedRequested = normalizeVariableName(requestedName);
normalizedNames = cell(size(variableNames));
for i = 1:numel(variableNames)
    normalizedNames{i} = normalizeVariableName(variableNames{i});
end
idx = find(strcmp(normalizedNames, normalizedRequested));
if numel(idx) == 1
    actualName = variableNames{idx};
end
end

function s = normalizeVariableName(s)
%NORMALIZEVARIABLENAME 用于新旧 MATLAB 列名之间的宽松匹配。
s = char(s);
try
    s = matlab.lang.makeValidName(s);
catch
end
s = lower(s);
s = regexprep(s, '[\s_\-\(\)\[\]\{\}/\\\.\,\:\;]+', '');
end

function mask = buildMask(D, variableName, operatorName, value)
x = D.(variableName);
switch lower(operatorName)
    case 'eq'
        mask = x == value;
    case 'lt'
        mask = x < value;
    case 'le'
        mask = x <= value;
    case 'gt'
        mask = x > value;
    case 'ge'
        mask = x >= value;
    otherwise
        error('不支持的亚组运算符：%s', operatorName);
end
mask = logical(mask(:));
end

function M = calculateMetrics(y, pred, ciLevel)
y = logical(y(:));
pred = logical(pred(:));
if numel(y) ~= numel(pred)
    error('y 与 pred 长度不一致。');
end

M = emptyMetricStruct();
M.n = numel(y);
M.positiveN = sum(y);
M.negativeN = sum(~y);
M.tp = sum(pred & y);
M.fn = sum(~pred & y);
M.tn = sum(~pred & ~y);
M.fp = sum(pred & ~y);

[M.sensitivity, M.sensitivityL, M.sensitivityU] = ...
    exactBinomialInterval(M.tp, M.positiveN, ciLevel);
[M.specificity, M.specificityL, M.specificityU] = ...
    exactBinomialInterval(M.tn, M.negativeN, ciLevel);
[M.accuracy, M.accuracyL, M.accuracyU] = ...
    exactBinomialInterval(M.tp + M.tn, M.n, ciLevel);
end

function M = emptyMetricStruct()
M = struct( ...
    'n',0,'positiveN',0,'negativeN',0,'tp',0,'fn',0,'tn',0,'fp',0, ...
    'sensitivity',NaN,'sensitivityL',NaN,'sensitivityU',NaN, ...
    'specificity',NaN,'specificityL',NaN,'specificityU',NaN, ...
    'accuracy',NaN,'accuracyL',NaN,'accuracyU',NaN);
end


function B = emptyBootstrapMetricStruct()
B = struct( ...
    'nBoot',0,'n',0,'positiveN',0,'negativeN',0, ...
    'sensitivityMean',NaN,'sensitivitySD',NaN, ...
    'specificityMean',NaN,'specificitySD',NaN, ...
    'accuracyMean',NaN,'accuracySD',NaN);
end


function [p, lower, upper] = exactBinomialInterval(k,n,ciLevel)
% Clopper-Pearson 精确二项置信区间，与第一步 binofit 一致。
if n<=0
    p=NaN; lower=NaN; upper=NaN;
    return;
end
p=k/n; alpha=(1-ciLevel)/2;
lower=0; upper=1;
if k>0, lower=betaincinv(alpha,k,n-k+1); end
if k<n, upper=betaincinv(1-alpha,k+1,n-k); end
end

function drawLimitedBottomAxis(ax, tickValues, usePercentLabels, yLimits, ...
    fontName, fontSize)
%DRAWLIMITEDBOTTOMAXIS 重画只到 1 为止的底部横轴及刻度。
% 主坐标轴仍保留额外的右侧空间用于 Mean/N 数值列，但横轴线不会延伸过去。
ax.XColor = 'none';
axisY = yLimits(1);
tickLength = 0.10;
labelY = axisY - tickLength - 0.035;

line(ax, [tickValues(1) tickValues(end)], [axisY axisY], ...
    'Color',[0 0 0], 'LineWidth',0.8, 'HandleVisibility','off', ...
    'Clipping','off');
for i = 1:numel(tickValues)
    x = tickValues(i);
    line(ax, [x x], [axisY axisY-tickLength], ...
        'Color',[0 0 0], 'LineWidth',0.8, 'HandleVisibility','off', ...
        'Clipping','off');
    if usePercentLabels
        tickLabel = sprintf('%d%%', round(100*x));
    elseif abs(x-round(x)) < 1e-10
        tickLabel = sprintf('%.0f', x);
    else
        tickLabel = sprintf('%.1f', x);
    end
    text(ax, x, labelY, tickLabel, ...
        'Color',[0 0 0], 'FontName',fontName, 'FontSize',fontSize, ...
        'HorizontalAlignment','center', 'VerticalAlignment','top', ...
        'Interpreter','none', 'Clipping','off');
end
end

function drawBootstrapSD(ax, valueMean, valueSD, y, colorValue, ...
    lineWidth, capHalfHeight)
%DRAWBOOTSTRAPSD 在水平柱末端绘制 mean ± 1 bootstrap SD。
if ~isfinite(valueMean) || ~isfinite(valueSD)
    return;
end
lowerValue = valueMean - valueSD;
upperValue = valueMean + valueSD;
line(ax, [lowerValue upperValue], [y y], 'Color',colorValue, ...
    'LineWidth',lineWidth, 'HandleVisibility','off');
line(ax, [lowerValue lowerValue], [y-capHalfHeight y+capHalfHeight], ...
    'Color',colorValue, 'LineWidth',lineWidth, 'HandleVisibility','off');
line(ax, [upperValue upperValue], [y-capHalfHeight y+capHalfHeight], ...
    'Color',colorValue, 'LineWidth',lineWidth, 'HandleVisibility','off');
end

function txt = formatMean(valueMean)
%FORMATMEAN 将 bootstrap 均值格式化为右侧数值标签；SD 由误差线表示。
if ~isfinite(valueMean)
    txt = 'NA';
else
    txt = sprintf('%.3f', valueMean);
end
end

function p = safeProportion(numerator, denominator)
%SAFEPROPORTION 避免空亚组除以 0；空亚组返回 0，随后单独标记为 NA。
p = zeros(size(denominator));
valid = denominator > 0;
p(valid) = numerator(valid) ./ denominator(valid);
end

function T = buildResultTable(defs, Mdev, Mtest, devCohortLabel, testCohortLabel)
nGroups = size(defs,1);
rows = cell(nGroups*2, 22);
r = 0;
for i = 1:nGroups
    r = r + 1;
    rows(r,:) = metricRow(defs(i,:), devCohortLabel, Mdev(i));
    r = r + 1;
    rows(r,:) = metricRow(defs(i,:), testCohortLabel, Mtest(i));
end

varNames = {'Section','Subgroup','Cohort','N','Outcome_positive_N','Outcome_negative_N', ...
    'TP','FN','TN','FP', ...
    'Sensitivity','Sensitivity_LCL','Sensitivity_UCL', ...
    'Specificity','Specificity_LCL','Specificity_UCL', ...
    'Accuracy','Accuracy_LCL','Accuracy_UCL', ...
    'Subgroup_variable','Operator','Cutoff_or_code'};
T = cell2table(rows, 'VariableNames', varNames);
end

function T = buildBootstrapResultTable(defs, MdevPlot, MtestPlot, ...
    BdevPlot, BtestPlot, devCohortLabel, testCohortLabel)
%BUILDBOOTSTRAPRESULTTABLE 导出原始点估计、bootstrap 均值与 bootstrap SD。
sectionLabels = [{'Overall'}; defs(:,1)];
subgroupLabels = [{'Overall'}; defs(:,2)];
nPlotGroups = numel(MdevPlot);
rows = cell(nPlotGroups*2, 17);
r = 0;
for i = 1:nPlotGroups
    r = r + 1;
    rows(r,:) = bootstrapMetricRow(sectionLabels{i}, subgroupLabels{i}, ...
        devCohortLabel, MdevPlot(i), BdevPlot(i));
    r = r + 1;
    rows(r,:) = bootstrapMetricRow(sectionLabels{i}, subgroupLabels{i}, ...
        testCohortLabel, MtestPlot(i), BtestPlot(i));
end

varNames = {'Section','Subgroup','Cohort','N','Outcome_positive_N', ...
    'Outcome_negative_N','Original_sensitivity','Bootstrap_sensitivity_mean', ...
    'Bootstrap_sensitivity_SD','Original_specificity', ...
    'Bootstrap_specificity_mean','Bootstrap_specificity_SD', ...
    'Original_accuracy','Bootstrap_accuracy_mean','Bootstrap_accuracy_SD', ...
    'Bootstrap_iterations','Bootstrap_method'};
T = cell2table(rows, 'VariableNames', varNames);
end

function row = bootstrapMetricRow(sectionName, subgroupName, cohortName, M, B)
row = {string(sectionName), string(subgroupName), string(cohortName), ...
    M.n, M.positiveN, M.negativeN, ...
    M.sensitivity, B.sensitivityMean, B.sensitivitySD, ...
    M.specificity, B.specificityMean, B.specificitySD, ...
    M.accuracy, B.accuracyMean, B.accuracySD, B.nBoot, ...
    string('Patient-level outcome-stratified; frozen model and cutoff')};
end

function row = metricRow(defRow, cohortName, M)
row = {string(defRow{1}), string(defRow{2}), string(cohortName), ...
    M.n, M.positiveN, M.negativeN, M.tp, M.fn, M.tn, M.fp, ...
    M.sensitivity, M.sensitivityL, M.sensitivityU, ...
    M.specificity, M.specificityL, M.specificityU, ...
    M.accuracy, M.accuracyL, M.accuracyU, ...
    string(defRow{3}), string(defRow{4}), double(defRow{5})};
end

function txt = formatNumber(x)
if abs(x - round(x)) < 1e-10
    txt = sprintf('%.0f', x);
else
    txt = sprintf('%.1f', x);
end
end



function txt=metricReport(num,den,p,lo,hi,ciLevel)
if den==0
    txt='NA (0 denominator)';
else
    txt=sprintf('%.1f%% (%d/%d; %.0f%% CI %.1f-%.1f%%)',100*p,num,den,100*ciLevel,100*lo,100*hi);
end
end
