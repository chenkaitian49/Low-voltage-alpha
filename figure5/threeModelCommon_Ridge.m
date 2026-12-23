function C = threeModelCommon_Ridge()
% ②+④. Fixed order: Clinical, EEG, Joint. No dependency on threeModelCommon.
C.loadData=@loadData;
C.buildDesign=@buildDesign;
C.schedule=@schedule;
C.makeFolds=@makeFolds;
C.fitRidge=@fitRidge;
C.predictRidge=@predictRidge;
C.computeROC=@computeROC;
C.performance=@performance;
C.delongTest=@delongTest;
C.nri_idi=@nri_idi;
C.bootstrapOne=@bootstrapOne;
C.smooth=@smoothCurve;
end

function D=loadData(path,cfg)
if verLessThan('matlab','9.9')  % R2020a
    T=readtable(path,'Sheet',1,'PreserveVariableNames',true);
else
    T=readtable(path,'Sheet',1,'VariableNamingRule','preserve');
end
names=strtrim(string(T.Properties.VariableNames));
keys={'POST_DIAG','PRE_DIAG','AGE','ETIOLOGY','DURATION','VAR1','VAR2','ALPHA_STAB','DELTA_STAB'};
V=nan(height(T),numel(keys));
for j=1:numel(keys)
    label=cfg.(['COL_' keys{j}]);
    ix=find(names==string(label));
    assert(isscalar(ix),'Missing or ambiguous input column: %s',label);
    a=T{:,ix};
    if ~isnumeric(a)
        s=strtrim(string(a));
        a=str2double(s);
        bad=isnan(a) & ~ismissing(s) & ~ismember(lower(s),["","na","n/a","nan","<missing>"]);
        assert(~any(bad),'Check nonnumeric values in %s.',label);
    end
    V(:,j)=double(a);
end
D=buildDesign(V);
end

function D=buildDesign(V)
% Input columns: post, pre, age, etiology, duration, Hz, amplitude, alpha, slow.
assert(size(V,2)==9,'Expected 9 input columns.');
post=V(:,1); pre=V(:,2); cause=V(:,4);
assert(all(ismember(cause(isfinite(cause)),[1 2 3])),'Unexpected etiology code.');
diag=[pre;post];
assert(all(ismember(diag(isfinite(diag)),1:4)),'Unexpected diagnosis code.');
stab=V(:,9); alpha=V(:,6)>=8; stab(alpha)=V(alpha,8);
% Clinical: age, duration, pre (1 UWS, 2 MCS-), anoxia (3 vs 1/2).
X=[V(:,3),V(:,5),pre,double(cause==3),V(:,6:7),stab];
excluded=pre>=3;
missing=~all(isfinite([post,cause,X]),2);
keep=~excluded & ~missing;
D.flow=[size(V,1),sum(excluded),sum(missing & ~excluded),sum(keep),sum(post(keep)>=3)];
D.X={X(keep,1:4),X(keep,5:7),X(keep,:)};
D.names={{'Age','Duration','preDiag','Anoxia'},{'DomFreq','BroadAmp','DomStability'}};
D.names{3}=[D.names{1},D.names{2}];
D.y=double(post(keep)>=3);
assert(numel(unique(D.y))==2,'Both outcome groups required.');
end

function [rows,bytes,source]=schedule(n,B,path)
% Reference file contains random draws only. If absent, use MATLAB streams.
if exist(path,'file')==2 && n==87 && B<=2000
    r=load(path,'bootRows','shuffleBytes');
    rows=double(r.bootRows(:,1:B)); bytes=r.shuffleBytes(:,1:B+1);
    assert(all(rows(:)>=1 & rows(:)<=n) && size(rows,1)==n && isa(bytes,'uint8'));
    source='NumPy MT19937(42), PCG64(20261219+b)';
else
    stream=RandStream('mt19937ar','Seed',42);
    rows=1+floor(rand(stream,n,B)*n);
    bytes=zeros(0,B+1,'uint8');
    source='MATLAB mt19937ar, bootstrap seed 42, CV seeds 20261219+b';
    warning('Using native MATLAB partitions. Results may differ from the reference analysis.');
end
end

function F=makeFolds(y,ids,bytes,b)
% IDs refer to original development rows. Duplicate draws never cross folds.
ids=ids(:); y=y(:);
[orig,ia,map]=unique(ids,'sorted'); %#ok<ASGLU>
labels=y(ia);
assert(isequal(labels(map),y),'Conflicting labels for duplicate rows.');
assert(min(sum(labels==1),sum(labels==0))>=2,'Too few distinct patients in one class.');
if isempty(bytes), stream=RandStream('mt19937ar','Seed',20261219+b); end
pos=0; G=zeros(numel(orig),5);
for rep=1:5
    for val=0:1
        a=find(labels==val);
        if isempty(bytes)
            a=a(randperm(stream,numel(a)));
        else
            % NumPy shuffle: rejection sampling with the lowest k bits.
            for i=numel(a):-1:2
                modulus=2^ceil(log2(i));
                j=i;
                while j>=i
                    pos=pos+1;
                    assert(pos<=numel(bytes),'Random plan exhausted.');
                    j=mod(double(bytes(pos)),modulus);
                end
                a([i,j+1])=a([j+1,i]);
            end
        end
        G(a,rep)=1+mod((0:numel(a)-1)',5);
    end
end
F=G(map,:);
end

function [Z,mu,sg]=standardize(X)
mu=mean(X,1); sg=std(X,0,1);
sg(sg==0)=1;
Z=[ones(size(X,1),1),(X-mu)./sg];
end

function out=fitRidge(X,y,F,grid)
% Mean logistic loss + lambda/2 * sum(beta(2:end).^2). No intercept penalty.
y=y(:); grid=grid(:)';
assert(size(F,1)==numel(y) && size(X,1)==numel(y));
assert(all(grid>0) && all(diff(grid)>0),'Grid must be positive and increasing.');
loss=zeros(size(grid)); used=0;
for r=1:size(F,2)
    for k=1:5
        va=F(:,r)==k; tr=~va;
        if ~any(va), continue; end
        yt=y(tr);
        [Z,mu,sg]=standardize(X(tr,:));
        A=[ones(sum(va),1),(X(va,:)-mu)./sg];
        co=zeros(size(Z,2),numel(grid));
        beta=zeros(size(Z,2),1);
        beta(1)=log(sum(yt)/sum(1-yt));
        for h=numel(grid):-1:1
            beta=solveLogit(Z,yt,grid(h),beta);
            co(:,h)=beta;
        end
        u=(1-2*y(va)).*(A*co);
        loss=loss+sum(max(u,0)+log1p(exp(-abs(u))),1);
        used=used+sum(va);
    end
end
assert(used==numel(y)*size(F,2),'Incomplete CV predictions.');
out.loss=loss/used;
[~,best]=min(out.loss);
out.lambda=grid(best);
[Z,out.mu,out.sg]=standardize(X);
out.beta=solveLogit(Z,y,out.lambda,zeros(size(Z,2),1));
end

function b=solveLogit(A,y,lambda,b)
% Damped Newton iterations. alpha is the sum-loss penalty equivalent.
alpha=numel(y)*lambda;
P=diag([0;ones(size(A,2)-1,1)])*alpha;
for it=1:100
    eta=A*b; p=1./(1+exp(-eta));
    g=A'*(y-p)-P*b;
    H=A'*(A.*(p.*(1-p)))+P;
    if lambda==0 && rcond(H)<1e-14, error('Ridge:Calibration','Unidentifiable calibration.'); end
    step=H\g;
    if any(~isfinite(step)), error('Ridge:Newton','Nonfinite Newton step.'); end
    if max(abs(step))<1e-8, return; end
    % A Newton step with small changes to log odds is safe. Backtrack large steps.
    if max(abs(A*step))>1
        prev=objective(eta,y,b,alpha);
        for h=1:35
            z=b+step;
            if objective(A*z,y,z,alpha)<=prev+1e-12, break; end
            step=step/2;
        end
    end
    b=b+step;
end
error('Ridge:Convergence','Logistic fit did not converge (lambda=%g).',lambda);
end

function v=objective(lp,y,b,pen)
u=(1-2*y).*lp;
v=sum(max(0,u)+log1p(exp(-abs(u))))+pen/2*sum(b(2:end).^2);
end

function p=predictRidge(fit,X)
assert(size(X,2)==numel(fit.mu),'Feature width differs from training.');
lp=fit.beta(1)+((X-fit.mu)./fit.sg)*fit.beta(2:end);
p=1./(1+exp(-lp));
end

function [fpr,tpr,thr,auc,cut]=computeROC(p,y)
% Keep the actual direction even when AUC < 0.5. Include ties as a block.
p=p(:); y=y(:); n1=sum(y); n0=numel(y)-n1;
assert(n1>0 && n0>0 && all(isfinite(p)));
[s,ord]=sort(p,'descend');
last=[diff(s)~=0;true];
tp=cumsum(y(ord)); fp=cumsum(1-y(ord));
tp=tp(last); fp=fp(last);
tpr=[0;tp/n1]; fpr=[0;fp/n0]; thr=[Inf;s(last)];
auc=trapz(fpr,tpr);
[~,h]=max(tp*n0-fp*n1); cut=thr(1+h);
end

function [v,cut]=performance(p,y,cut)
% Same Youden threshold applied to both evaluations of each bootstrap fit.
[~,~,~,auc,c]=computeROC(p,y);
if nargin<3, cut=c; end
pr=p>=cut;
lp=log(max(1e-6,min(1-1e-6,p))./max(1e-6,min(1-1e-6,1-p)));
mu=mean(lp); sg=std(lp);
off=NaN; slope=NaN; a=NaN;
if sg>0
    off=fzero(@(x)sum(1./(1+exp(-lp-x)))-sum(y),[-100 100]);
    try
        ab=solveLogit([ones(size(lp)),(lp-mu)/sg],y,0,[0;0]);
        slope=ab(2)/sg; a=ab(1)-mu*slope;
    catch ME
        if ~strncmp(ME.identifier,'Ridge:',6), rethrow(ME); end
    end
end
v=[auc,mean((p-y).^2),off,slope,a,mean(pr(y==1)),mean(~pr(y==0)),mean(pr==y)];
end

function [p,d]=delongTest(a,b,y)
% Correlated area contrast. Row and column placements include half of ties.
s=a(y==1)-a(y==0)'; t=b(y==1)-b(y==0)';
z=double(s>0)+0.5*(s==0)-double(t>0)-0.5*(t==0);
d=mean(z(:)); se=sqrt(var(mean(z,2))/size(z,1)+var(mean(z,1))/size(z,2));
if se>0, p=erfc(abs(d)/se/sqrt(2)); elseif d==0, p=1; else, p=NaN; end
end

function v=nri_idi(old,new,y,thr)
d=new-old; ev=y==1; ne=~ev;
e=mean(sign(d(ev))); n=-mean(sign(d(ne)));
delta=sum(new>=thr(:)',2)-sum(old>=thr(:)',2);
v=[e+n,e,n,mean(d(ev))-mean(d(ne)),mean(sign(delta(ev)))-mean(sign(delta(ne)))];
end

function v=smoothCurve(p,y,x)
h=0.9*min(std(p),iqr(p)/1.34)*numel(p)^(-1/5);
if h<=0, h=0.1; end
w=exp(-0.5*((p-x)/h).^2); mass=sum(w,1);
v=(y'*w)./max(mass,realmin);
v(mass<1e-8)=NaN;
end

function out=bootstrapOne(X,y,sel,bytes,b,cfg)
% The main predictions are NOT reused to estimate optimism.
yb=y(sel); F=makeFolds(yb,sel,bytes,b);
out.diff=nan(3,8); out.lambda=nan(1,3); out.reclass=nan(2,5);
pb=zeros(numel(sel),3);
for j=1:3
    xb=X{j}(sel,:);
    fit=fitRidge(xb,yb,F,cfg.grid);
    out.lambda(j)=fit.lambda;
    po=predictRidge(fit,X{j}); pb(:,j)=po(sel);
    [train,cut]=performance(pb(:,j),yb);
    orig=performance(po,y,cut);
    out.diff(j,:)=train-orig;
end
for j=1:2
    out.reclass(j,:)=nri_idi(pb(:,j),pb(:,3),yb,cfg.nriThr);
end
end

