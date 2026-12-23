%% DoC | Ridge logistic regression | development and internal validation
% Run this whole script with threeModelCommon_Ridge.m in the same folder.
% The supplied random plan reproduces the earlier split schedule without Python.
% No external validation data are read. Model order: Clinical, EEG, Joint.
clear; clc; close all;
rootDir=fileparts(mfilename('fullpath'));
if isempty(rootDir), rootDir=pwd; end
addpath(rootDir);
C=threeModelCommon_Ridge();

%% 固定输入和输出路径
cfg.INPUT_FILE='E:\WorkPlace\低波幅快波机器学习excel-最高占比\合并结果_v4_filled.xlsx';
OUTPUT_DIR='F:\EEG\LowVoltageResearch\OutputResult\V3\3模型对比\3model_revise';
N_BOOT=2000;                    % 正式分析 2000 次
USE_PARALLEL=false;             % 有 Parallel Computing Toolbox 时可设为 true
N_BINS=5;
cfg.grid=logspace(-5,1,31);
cfg.nriThr=[0.2 0.4 0.6];
cfg.COL_POST_DIAG = 'post Diagnosis ( VS=1 MCS-=2 MCS+=3 EMCS=4)';
cfg.COL_PRE_DIAG  = 'pre Diagnosis ( VS=1 MCS-=2 MCS+=3 EMCS=4)';
cfg.COL_AGE       = 'Age';
cfg.COL_ETIOLOGY  = 'Etiology (trauma=1 stroke=2 ischemia=3)';
cfg.COL_DURATION  = 'Duration';
cfg.COL_VAR1      = 'Mean_Freq_Hz';
cfg.COL_VAR2      = 'Broadband_Amplitude_Mean';
cfg.COL_ALPHA_STAB= 'Alpha_Stability';
cfg.COL_DELTA_STAB= 'DeltaTheta_Stability';
modelNames={'Clinical','EEG','Joint'};
plotNames={'M_{clin}','M_{eeg}','M_{joint}'};
colors=[148 206 229;182 208 147;200 180 216]/255;
weights=[2.0 2.0 2.4];
assert(isfile(cfg.INPUT_FILE),'输入文件不存在: %s',cfg.INPUT_FILE);
assert(N_BOOT>=2 && N_BOOT==floor(N_BOOT),'N_BOOT must be an integer >=2.');
if N_BOOT~=2000
    OUTPUT_DIR=fullfile(OUTPUT_DIR,sprintf('trial_B%d',N_BOOT));
    warning('Trial run only. Set N_BOOT to 2000 for publication outputs.');
end
if ~exist(OUTPUT_DIR,'dir'), mkdir(OUTPUT_DIR); end

%% 固定终点、共同完整病例和三套变量
D=C.loadData(cfg.INPUT_FILE,cfg);
X=D.X; y=D.y; N=numel(y);
fprintf('Read %d. Excluded at baseline %d. Incomplete among eligible %d. Modelled %d, events %d.\n',D.flow);
if ~isequal(D.flow(4:5),[87 24])
    warning('Development cohort differs from the expected 87 patients / 24 events. Verify input.');
end
[rows,tape,planSource]=C.schedule(N,N_BOOT,fullfile(rootDir,'ridge_random_plan.mat'));
F=C.makeFolds(y,(1:N)',tape(:,1),0);
P=zeros(N,3); fits=cell(1,3); app=nan(3,8); cuts=nan(1,3);
hlStats=nan(3,3);
for m=1:3
    fits{m}=C.fitRidge(X{m},y,F,cfg.grid);
    P(:,m)=C.predictRidge(fits{m},X{m});
    [app(m,:),cuts(m)]=C.performance(P(:,m),y);
    fits{m}.features=D.names{m};
    fits{m}.name=modelNames{m};
    fits{m}.cutoff=cuts(m);
    d0=struct('name',modelNames{m});
    DX(m)=diagMetrics(P(:,m),y,C,d0); %#ok<SAGROW>
    assert(DX(m).cutoff==cuts(m),'Inconsistent threshold.');
    [hlStats(m,1),hlStats(m,2),hlStats(m,3)]=hosmerLemeshow(P(:,m),y,N_BINS);
    fprintf('%s | lambda %.8g | apparent AUC %.4f | cutoff %.5f\n',modelNames{m},fits{m}.lambda,app(m,1),cuts(m));
end
% 保存完整精度的冻结模型。每列均用训练均值和样本标准差，包含二元指示列。
spec=struct('bandBoundaryHz',8,'anoxiaCode',3,'nonAnoxiaCodes',[1 2], ...
    'eligiblePreCodes',[1 2],'positivePostCodes',[3 4],'grid',cfg.grid, ...
    'cvRepeats',5,'cvFolds',5,'n',N,'events',sum(y),'plan',planSource);
save(fullfile(OUTPUT_DIR,'ridge_models.mat'),'fits','spec','modelNames');
writeCoefficients(OUTPUT_DIR,fits);
writeDiagMetrics(OUTPUT_DIR,N,y,DX);
% 与预测完全分开的普通 Logistic，仅用于 EEG 指标关联分析。
writeEEGAssociation(OUTPUT_DIR,X{2},y,D.names{2});

%% 一组患者级 bootstrap：重拟合用于 optimism，固定模型用于表观指标 CI 和曲线带
% 每次在重抽样内按患者分组，重新标准化、重复分层五折调参、拟合、定阈值。
% 若拟合失败，立即指出轮次，避免静默跳过。仅不可估计的校准指标单独计数。
fprintf('Bootstrap with nested tuning, B=%d. %s\n',N_BOOT,planSource);
B=cell(N_BOOT,1);
if USE_PARALLEL && license('test','Distrib_Computing_Toolbox')
    parfor b=1:N_BOOT
        B{b}=oneDraw(C,X,y,rows(:,b),tape(:,b+1),b,cfg);
    end
else
    for b=1:N_BOOT
        B{b}=oneDraw(C,X,y,rows(:,b),tape(:,b+1),b,cfg);
        if mod(b,50)==0 || b==1, fprintf('Bootstrap %d / %d\n',b,N_BOOT); end
    end
end
gridX=linspace(0,1,101);
fixedStats=nan(N_BOOT,5,3); % patient draw x metric (app columns 1:5) x model
curve=nan(N_BOOT,numel(gridX),3);
delta=nan(3,8,N_BOOT); rec=nan(2,5,N_BOOT); chosen=nan(N_BOOT,3);
for b=1:N_BOOT
    delta(:,:,b)=B{b}.diff; rec(:,:,b)=B{b}.reclass; chosen(b,:)=B{b}.lambda;
    ii=rows(:,b); yb=y(ii);
    for m=1:3
        pb=P(ii,m);
        % Keep the original Ridge predictions fixed, refit calibration per draw.
        v=C.performance(pb,yb);
        fixedStats(b,:,m)=v(1:5);
        curve(b,:,m)=C.smooth(pb,yb,gridX);
    end
end
valid=sum(isfinite(delta),3);
assert(all(valid(:,1)==N_BOOT),'Incomplete AUC correction.');
if any(valid(:)<N_BOOT), warning('Some calibration estimates unavailable. See performance.csv.'); end
avgDiff=mean(delta,3,'omitnan');
corrected=app-avgDiff;
aucFix=reshape(fixedStats(:,1,:),N_BOOT,3);
% Percentile CIs for apparent estimates only. Count valid draws separately
% from the refitted models used for optimism correction.
appCI=nan(3,5,2);
ciValid=zeros(3,5);
for m=1:3
    for j=1:5
        z=fixedStats(:,j,m);
        z=z(isfinite(z));
        ciValid(m,j)=numel(z);
        if numel(z)>=2 && isfinite(app(m,j))
            appCI(m,j,:)=reshape(quantile(z,[.025 .975]),1,1,2);
        end
    end
end
if any(ciValid(:)<N_BOOT)
    warning('Incomplete apparent CIs. See ApparentCIValidBootstraps in performance.csv.');
end
ciA=reshape(appCI(:,1,:),3,2);
ciB=reshape(appCI(:,2,:),3,2);
% Smooth apparent curves and pointwise bands only over observed prediction support.
cal=nan(3,numel(gridX)); lo=cal; hi=cal;
for m=1:3
    inside=gridX>=min(P(:,m)) & gridX<=max(P(:,m));
    cal(m,inside)=mean(curve(:,inside,m),1,'omitnan');
    bounds=quantile(curve(:,inside,m),[.025 .975],1);
    lo(m,inside)=bounds(1,:); hi(m,inside)=bounds(2,:);
end
metricNames={'AUC','Brier','CITL','CalibrationSlope','CalibrationIntercept','Sensitivity','Specificity','Accuracy'};
writePerformance(OUTPUT_DIR,modelNames,metricNames,app,avgDiff,corrected,valid,appCI,ciValid,chosen,fits,hlStats,D.flow,planSource);
writeComparisons(OUTPUT_DIR,C,P,y,modelNames,aucFix,corrected,cfg.nriThr,rec);
save(fullfile(OUTPUT_DIR,'ridge_validation.mat'),'app','avgDiff','corrected','valid', ...
    'ciA','ciB','appCI','ciValid','hlStats','metricNames','modelNames','cuts','chosen','gridX','cal','lo','hi','N_BOOT');
disp(table(modelNames',app(:,1),corrected(:,1),app(:,2),corrected(:,2),corrected(:,4), ...
    'VariableNames',{'Model','ApparentAUC','CorrectedAUC','ApparentBrier','CorrectedBrier','CorrectedSlope'}));

%% Figure 4D. Apparent ROC. Legend includes optimism-corrected AUC.
fig1=figure('Name','Discrimination','Position',[120 280 530 490],'Color','w');
ax=axes(fig1); hold(ax,'on');
plot(ax,[0 1],[0 1],'--','Color',[.6 .6 .6],'LineWidth',1.1);
hh=gobjects(1,3); labels=cell(1,3);
for m=1:3
    [fpr,tpr]=C.computeROC(P(:,m),y);
    hh(m)=plot(ax,fpr,tpr,'-','Color',colors(m,:)*0.85,'LineWidth',weights(m));
    labels{m}=sprintf('%s (AUC = %.3f, corrected AUC = %.3f)',plotNames{m},app(m,1),corrected(m,1));
end
xlim(ax,[0 1]); ylim(ax,[0 1]); axis(ax,'square');
xlabel(ax,'1 - Specificity'); ylabel(ax,'Sensitivity');
legend(ax,hh,labels,'Location','southeast','FontSize',8.5,'Box','off','Interpreter','tex');
finishFigure(fig1,ax,OUTPUT_DIR,'discrimination_3models');

%% Figure 4E. Apparent decision curves.
pt=linspace(.01,.80,100); prev=mean(y);
nbAll=prev-(1-prev).*pt./(1-pt); nbNone=zeros(size(pt)); nb=zeros(3,numel(pt));
fig2=figure('Name','ClinicalUtility','Position',[150 120 500 440],'Color','w');
ax=axes(fig2); hold(ax,'on'); hh=gobjects(1,5);
hh(4)=plot(ax,pt,nbAll,'--','Color',[.35 .35 .35],'LineWidth',1.1);
hh(5)=plot(ax,pt,nbNone,'-','Color',[.55 .55 .55],'LineWidth',1.1);
for m=1:3
    nb(m,:)=netBenefit(P(:,m),y,pt);
    hh(m)=plot(ax,pt,nb(m,:),'-','Color',colors(m,:)*0.85,'LineWidth',weights(m));
end
xlim(ax,[0 .8]); ylim(ax,[max(-.05,-prev*.5),max(.05,max(nb(:))*1.15)]);
xlabel(ax,'Threshold probability'); ylabel(ax,'Net benefit');
legend(ax,hh([5 4 1 2 3]),[{'None','All'},plotNames],'Location','northeast','FontSize',8.5,'Box','off','Interpreter','tex');
finishFigure(fig2,ax,OUTPUT_DIR,'dca_nri_idi_3models');
writetable(array2table([pt',nb',nbAll',nbNone'],'VariableNames', ...
    {'Threshold','Clinical','EEG','Joint','TreatAll','TreatNone'}),fullfile(OUTPUT_DIR,'dca_curves.csv'));

%% Figure 4F. Apparent calibration, 95% pointwise bands, five bins, Joint rug.
fig3=figure('Name','Calibration','Position',[180 90 490 460],'Color','w');
ax=axes(fig3); hold(ax,'on'); hh=gobjects(1,3);
% Plot only: use AllInOne2 kernel smoothing, including extrapolated tails.
% Keep the support-limited estimates in ridge_validation.mat unchanged.
xgrid=linspace(0,1,50);
plotBoot=nan(N_BOOT,numel(xgrid),3);
for b=1:N_BOOT
    ii=rows(:,b);
    for m=1:3
        plotBoot(b,:,m)=kreg(P(ii,m),y(ii),xgrid);
    end
end
plot(ax,[0 1],[0 1],'--','Color',[.55 .55 .55],'LineWidth',1.1);
for m=1:3
    layer=plotBoot(:,:,m);
    ys=mean(layer,1,'omitnan');
    yl=quantile(layer,0.025,1); yu=quantile(layer,0.975,1);
    good=~isnan(ys);
    xx=xgrid(good);
    fill(ax,[xx fliplr(xx)],[yl(good) fliplr(yu(good))],colors(m,:), ...
        'FaceAlpha',0.15,'EdgeColor','none','HandleVisibility','off');
    hh(m)=plot(ax,xx,min(max(ys(good),0),1),'-','Color',colors(m,:)*0.85,'LineWidth',weights(m));
    [bx,by]=binCalib(P(:,m),y,N_BINS);
    scatter(ax,bx,by,40,colors(m,:),'filled','MarkerEdgeColor','w','LineWidth',0.6,'HandleVisibility','off');
end
pr=P(P(:,3)<=0.7,3)';
line(ax,[pr;pr],repmat([-.024;-.006],1,numel(pr)),'Clipping','off','Color',colors(3,:)*.7,'LineWidth',.8,'HandleVisibility','off');
xlim(ax,[0 0.7]); ylim(ax,[0 0.7]); axis(ax,'square'); xticks(ax,0:0.1:0.7); yticks(ax,0:0.1:0.7);
ax.XAxis.TickLabelGapOffset=8;
xlabel(ax,'Predicted probability'); ylabel(ax,'Observed proportion');
legend(ax,hh,plotNames,'Location','northwest','FontSize',8.5,'Box','off','Interpreter','tex');
finishFigure(fig3,ax,OUTPUT_DIR,'calibration_3models');
fprintf('Completed. Results saved to %s\n',OUTPUT_DIR);

%% Functions
function yhat = kreg(x, y, xq)
    x=x(:); y=y(:); xq=xq(:)';
    h=0.9*min(std(x),iqr(x)/1.34)*numel(x)^(-1/5);
    if h<=0||isnan(h); h=0.1; end
    yhat=nan(1,numel(xq));
    for k=1:numel(xq)
        w=exp(-0.5*((x-xq(k))/h).^2); sw=sum(w);
        if sw>0; yhat(k)=sum(w.*y)/sw; end
    end
end

function res=oneDraw(C,X,y,sel,bytes,b,cfg)
try
    res=C.bootstrapOne(X,y,sel,bytes,b,cfg);
catch err
    error('Ridge:Bootstrap','Bootstrap %d failed: %s',b,err.message);
end
end

function finishFigure(fig,ax,out,base)
set(ax,'TickDir','out','Box','off','FontSize',9);
set([ax.XLabel ax.YLabel],'FontSize',10);
exportgraphics(fig,fullfile(out,[base '.png']),'Resolution',300);
exportgraphics(fig,fullfile(out,[base '.pdf']),'ContentType','vector');
end

function writeCoefficients(out,fits)
rows=cell(0,8);
for j=1:3
    f=fits{j}; names=[{'Intercept'},f.features];
    raw=f.beta(2:end)./f.sg(:);
    raw=[f.beta(1)-f.mu*raw;raw]; mu=[NaN,f.mu]; sg=[NaN,f.sg];
    for k=1:numel(names)
        rows(end+1,:)={f.name,names{k},f.lambda,mu(k),sg(k),f.beta(k),raw(k),f.cutoff}; %#ok<AGROW>
    end
end
writetable(cell2table(rows,'VariableNames',{'Model','Feature','Lambda','Mean','SD','BetaStandardized','BetaRaw','Cutoff'}), ...
    fullfile(out,'ridge_coefficients.csv'));
end

function writePerformance(out,names,metrics,app,md,cor,valid,appCI,ciValid,chosen,fits,hl,flow,plan)
rows=cell(0,9);
for m=1:3
    for j=1:numel(metrics)
        ci=[NaN NaN];
        nCI=NaN;
        if j<=size(appCI,2)
            ci=reshape(appCI(m,j,:),1,2);
            nCI=ciValid(m,j);
        end
        rows(end+1,:)={names{m},metrics{j},app(m,j),ci(1),ci(2),md(m,j),cor(m,j),valid(m,j),nCI}; %#ok<AGROW>
    end
end
writetable(cell2table(rows,'VariableNames',{'Model','Metric','Apparent','ApparentLower95','ApparentUpper95', ...
    'MeanOptimism','OptimismCorrected','ValidBootstraps','ApparentCIValidBootstraps'}),fullfile(out,'performance.csv'));
writetable(array2table(chosen,'VariableNames',names),fullfile(out,'bootstrap_lambda.csv'));
fid=openLog(out,'calibration_summary.txt'); cleaner=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Development | N=%d, events=%d | B=%d\n%s\n',flow(4),flow(5),size(chosen,1),plan);
fprintf(fid,'CITL fixes slope at 1. CalibrationIntercept is jointly estimated with slope.\n');
fprintf(fid,'95%% CIs use patient bootstrap percentiles with fixed predictions and apply only to apparent estimates.\n');
fprintf(fid,'Curves are apparent, with pointwise bootstrap bands. HL is apparent only.\n');
for m=1:3
    fprintf(fid,'\n%s | lambda %.9g | bootstrap lambda at upper grid limit: %d/%d\n', ...
        names{m},fits{m}.lambda,sum(chosen(:,m)==10),size(chosen,1));
    for j=2:5
        fprintf(fid,'%-22s apparent %.6f   95%% CI [%.6f, %.6f] (valid %d)   mean difference %+.6f   corrected %.6f   valid %d\n', ...
            metrics{j},app(m,j),appCI(m,j,1),appCI(m,j,2),ciValid(m,j),md(m,j),cor(m,j),valid(m,j));
    end
    fprintf(fid,'Hosmer-Lemeshow chi2=%.4f df=%d p=%.5g\n',hl(m,:));
end
end

function writeComparisons(out,C,P,y,names,aucFix,cor,thr,rec)
% Clinical is the primary reference for the added value of EEG.
pairs=[3 1;3 2;1 2]; rows=cell(0,7); rr=cell(0,5);
fid=openLog(out,'discrimination_summary.txt'); clean1=onCleanup(@()fclose(fid)); %#ok<NASGU>
f2=openLog(out,'dca_nri_idi_summary.txt'); clean2=onCleanup(@()fclose(f2)); %#ok<NASGU>
fprintf(fid,'Ridge development | N=%d, events=%d | B=%d\n',numel(y),sum(y),size(aucFix,1));
fprintf(fid,'CI and paired DeLong comparisons refer to apparent performance only.\n');
fprintf(fid,'Corrected AUC is a scalar bootstrap estimate. ROC curves use apparent probabilities.\n');
for j=1:3
    [~,~,~,a]=C.computeROC(P(:,j),y);
    ci=quantile(aucFix(:,j),[.025 .975]);
    fprintf(fid,'%s  apparent AUC %.6f [%.6f, %.6f]  corrected AUC %.6f\n',names{j},a,ci(1),ci(2),cor(j,1));
end
for r=1:size(pairs,1)
    i=pairs(r,1); j=pairs(r,2);
    [pv,da]=C.delongTest(P(:,i),P(:,j),y);
    ci=quantile(aucFix(:,i)-aucFix(:,j),[.025 .975]);
    dd=cor(i,1)-cor(j,1);
    rows(r,:)={names{i},names{j},da,ci(1),ci(2),pv,dd};
    fprintf(fid,'%s minus %s | apparent dAUC %+.6f [%.6f, %.6f] | DeLong p=%.6g | corrected difference %+.6f\n', ...
        names{i},names{j},da,ci(1),ci(2),pv,dd);
end
writetable(cell2table(rows,'VariableNames',{'Model','Reference','ApparentDeltaAUC','Lower95','Upper95', ...
    'DeLongP','DifferenceOfCorrectedAUCs'}),fullfile(out,'auc_comparisons.csv'));
fprintf(f2,'Apparent net benefit | N=%d events=%d\n',numel(y),sum(y));
fprintf(f2,'Threshold  Clinical     EEG       Joint    TreatAll  TreatNone\n');
for q=.1:.1:.5
    nb=arrayfun(@(j)netBenefit(P(:,j),y,q),1:3);
    fprintf(f2,'%.2f      %+.5f   %+.5f  %+.5f  %+.5f  0\n',q,nb(1),nb(2),nb(3),mean(y)-(1-mean(y))*q/(1-q));
end
fprintf(f2,'\nApparent reclassification. Refit percentile intervals, not optimism-corrected.\n');
fprintf(f2,'Risk cut points: '); fprintf(f2,' %.2f',thr); fprintf(f2,'\n');
fields={'ContinuousNRI','NRIevents','NRInonevents','IDI','CategoricalNRI'};
for j=1:2
    v=C.nri_idi(P(:,j),P(:,3),y,thr);
    fprintf(f2,'\nJoint vs %s\n',names{j});
    for k=1:5
        ci=quantile(reshape(rec(j,k,:),[],1),[.025 .975]);
        rr(end+1,:)={names{j},fields{k},v(k),ci(1),ci(2)}; %#ok<AGROW>
        fprintf(f2,'%-20s %+.6f [%.6f, %.6f]\n',fields{k},v(k),ci(1),ci(2));
    end
end
writetable(cell2table(rr,'VariableNames',{'ReferenceForJoint','Metric','Apparent','Lower95','Upper95'}), ...
    fullfile(out,'nri_idi.csv'));
end

function fid=openLog(out,name)
fid=fopen(fullfile(out,name),'w','n','UTF-8');
assert(fid>0,'Cannot create %s.',name);
end

function writeEEGAssociation(out,X,y,names)
% Independent association analysis only. No Ridge probabilities or Wald tests are mixed.
sg=std(X,0,1);
if any(sg==0), error('Constant EEG feature in association analysis.'); end
mdl=fitglm((X-mean(X,1))./sg,y,'Distribution','binomial','Link','logit');
coef=mdl.Coefficients;
beta=coef.Estimate(2:end); se=coef.SE(2:end); p=coef.pValue(2:end);
sd=sg(:); z=norminv(.975);
lower=beta-z*se; upper=beta+z*se;
T=table(string(names(:)),sd,beta,se,exp(beta),exp(lower),exp(upper),p, ...
    exp(beta./sd),exp(lower./sd),exp(upper./sd), ...
    'VariableNames',{'EEG_Metric','SD_in_Modelling_Cohort','Beta_per1SD','SE_per1SD','OR_per1SD', ...
    'CI95_L_per1SD','CI95_U_per1SD','Wald_P','OR_perRawUnit','CI95_L_perRawUnit','CI95_U_perRawUnit'});
writetable(T,fullfile(out,'eeg_association_unpenalized_OR_95CI.csv'));
fid=openLog(out,'eeg_association_unpenalized_OR_95CI.txt'); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'Unpenalized multivariable logistic association model only, n=%d. Separate from Ridge prediction.\n',numel(y));
fprintf(fid,'All three EEG variables included together. Normal Wald intervals and two-sided P values.\n');
for j=1:numel(names)
    fprintf(fid,'%s | 1 SD: OR %.6f [%.6f, %.6f], P=%.6g | raw unit: %.6f [%.6f, %.6f]\n', ...
        names{j},exp(beta(j)),exp(lower(j)),exp(upper(j)),p(j),exp(beta(j)/sd(j)),exp(lower(j)/sd(j)),exp(upper(j)/sd(j)));
end
end

function d = diagMetrics(p, y, C, d)
    p = p(:); y = y(:);
    [~,~,~,~,cut] = C.computeROC(p,y);
    pred = double(p >= cut);
    TP=sum(pred==1 & y==1); TN=sum(pred==0 & y==0);
    FP=sum(pred==1 & y==0); FN=sum(pred==0 & y==1);
    N = numel(y);
    d.cutoff = cut;
    d.TP=TP; d.TN=TN; d.FP=FP; d.FN=FN;
    d.Sen    = TP / max(TP+FN,1);          % 灵敏度
    d.Spe    = TN / max(TN+FP,1);          % 特异度
    d.Acc    = (TP+TN) / N;                % 准确率

    % 新增：保留各指标的分子、分母，计算双侧 Clopper-Pearson 精确95% CI。
    % CI 基于既定分类阈值下的实际计数，不改变原有模型或 Youden 阈值。
    d.SenNum = TP;    d.SenDen = TP+FN;
    d.SpeNum = TN;    d.SpeDen = TN+FP;
    d.AccNum = TP+TN; d.AccDen = N;
    d.SenCI = [NaN NaN]; d.SpeCI = [NaN NaN]; d.AccCI = [NaN NaN];
    if d.SenDen > 0
        [~, d.SenCI] = binofit(d.SenNum, d.SenDen, 0.05);
    end
    if d.SpeDen > 0
        [~, d.SpeCI] = binofit(d.SpeNum, d.SpeDen, 0.05);
    end
    if d.AccDen > 0
        [~, d.AccCI] = binofit(d.AccNum, d.AccDen, 0.05);
    end

    d.Youden = d.Sen + d.Spe - 1;          % Youden 指数
    d.PPV    = TP / max(TP+FP,1);
    d.NPV    = TN / max(TN+FN,1);
    d.PLR    = d.Sen / max(1-d.Spe,eps);   % 阳性似然比
    d.NLR    = (1-d.Sen) / max(d.Spe,eps); % 阴性似然比
    d.F1     = 2*TP / max(2*TP+FP+FN,1);
end

function writeDiagMetrics(OUT, N, y, DX)
    % --- txt 汇总 ---
    fid=openLog(OUT,'diagnostic_metrics_summary.txt');
    L=@(varargin) fprintf2(fid,varargin{:});
    sep=repmat('=',1,64);
    L('%s\n  三个 Ridge 模型的表观分类指标（Youden 最优阈值）\n%s\n',sep,sep);
    L('生成时间: %s\n',datestr(now));
    L('样本: n=%d (阳性=%d, 阴性=%d)\n\n',N,sum(y==1),sum(y==0));
    L('%-12s %8s %8s %8s %8s %8s %8s %8s\n', ...
        'Model','Cutoff','Sen','Spe','Acc','Youden','PPV','NPV');
    L('%s\n',repmat('-',1,64));
    for m=1:numel(DX)
        d=DX(m);
        L('%-12s %8.4f %8.3f %8.3f %8.3f %8.3f %8.3f %8.3f\n', ...
            d.name, d.cutoff, d.Sen, d.Spe, d.Acc, d.Youden, d.PPV, d.NPV);
    end
    L('\n分类性能（分子/分母及95%% CI；Clopper-Pearson精确二项法）:\n%s\n',repmat('-',1,64));
    for m=1:numel(DX)
        d=DX(m);
        L('[%s]\n',d.name);
        L('  Sensitivity: %d/%d = %.1f%% (95%% CI %.1f–%.1f%%)\n', ...
            d.SenNum,d.SenDen,100*d.Sen,100*d.SenCI(1),100*d.SenCI(2));
        L('  Specificity: %d/%d = %.1f%% (95%% CI %.1f–%.1f%%)\n', ...
            d.SpeNum,d.SpeDen,100*d.Spe,100*d.SpeCI(1),100*d.SpeCI(2));
        L('  Accuracy:    %d/%d = %.1f%% (95%% CI %.1f–%.1f%%)\n\n', ...
            d.AccNum,d.AccDen,100*d.Acc,100*d.AccCI(1),100*d.AccCI(2));
    end
    L('\n混淆矩阵与附加指标:\n%s\n',repmat('-',1,64));
    for m=1:numel(DX)
        d=DX(m);
        L('[%s]\n',d.name);
        L('  TP=%d  TN=%d  FP=%d  FN=%d\n',d.TP,d.TN,d.FP,d.FN);
        L('  PLR=%.3f  NLR=%.3f  F1=%.3f\n\n',d.PLR,d.NLR,d.F1);
    end
    fclose(fid);

    % --- csv（便于直接放入论文/Excel）---
    fid=openLog(OUT,'diagnostic_metrics.csv');
    % 保留原CSV列名和顺序；新增计数及置信区间列（CI以0–1比例输出）。
    fprintf(fid,['Model,Cutoff,Sensitivity,Specificity,Accuracy,Youden,PPV,NPV,PLR,NLR,F1,TP,TN,FP,FN,' ...
        'Sensitivity_Num,Sensitivity_Den,Sensitivity_CI95_Lower,Sensitivity_CI95_Upper,' ...
        'Specificity_Num,Specificity_Den,Specificity_CI95_Lower,Specificity_CI95_Upper,' ...
        'Accuracy_Num,Accuracy_Den,Accuracy_CI95_Lower,Accuracy_CI95_Upper\n']);
    for m=1:numel(DX)
        d=DX(m);
        fprintf(fid,['%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%d,' ...
            '%d,%d,%.4f,%.4f,%d,%d,%.4f,%.4f,%d,%d,%.4f,%.4f\n'], ...
            d.name,d.cutoff,d.Sen,d.Spe,d.Acc,d.Youden,d.PPV,d.NPV,d.PLR,d.NLR,d.F1, ...
            d.TP,d.TN,d.FP,d.FN, ...
            d.SenNum,d.SenDen,d.SenCI(1),d.SenCI(2), ...
            d.SpeNum,d.SpeDen,d.SpeCI(1),d.SpeCI(2), ...
            d.AccNum,d.AccDen,d.AccCI(1),d.AccCI(2));
    end
    fclose(fid);
    fprintf('分类指标已保存 (diagnostic_metrics_summary.txt / diagnostic_metrics.csv)\n');
end
function nb = netBenefit(p, y, pt)
    N=numel(y); nb=zeros(size(pt));
    for i=1:numel(pt)
        thr=pt(i); pred=p>=thr;
        TP=sum(pred&y==1); FP=sum(pred&y==0);
        nb(i)=TP/N-(FP/N)*(thr/(1-thr));
    end
end

function [HL,dof,pval] = hosmerLemeshow(p, y, g)
    [ps,ord]=sort(p); ys=y(ord);
    edges=quantile(ps,linspace(0,1,g+1)); edges(1)=edges(1)-1e-9; edges(end)=edges(end)+1e-9;
    HL=0; used=0;
    for i=1:g
        mask=ps>edges(i)&ps<=edges(i+1); n=sum(mask);
        if n==0; continue; end
        obs=sum(ys(mask)); exp=sum(ps(mask));
        if exp<=0||exp>=n; continue; end
        HL=HL+(obs-exp)^2/(exp*(1-exp/n)); used=used+1;
    end
    dof=max(used-2,1); pval=1-chi2cdf(HL,dof);
end

function [bx,by] = binCalib(p, y, g)
    [ps,ord]=sort(p); ys=y(ord);
    edges=quantile(ps,linspace(0,1,g+1)); edges(1)=edges(1)-1e-9; edges(end)=edges(end)+1e-9;
    bx=nan(g,1); by=nan(g,1);
    for i=1:g
        mask=ps>edges(i)&ps<=edges(i+1);
        if sum(mask)==0; continue; end
        bx(i)=mean(ps(mask)); by(i)=mean(ys(mask));
    end
    keep=~isnan(bx); bx=bx(keep); by=by(keep);
end

function fprintf2(fid, varargin)
    fprintf(varargin{:});
    if ~isempty(fid)&&fid>0; fprintf(fid,varargin{:}); end
end


