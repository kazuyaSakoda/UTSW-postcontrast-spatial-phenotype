function [histogramFeatures, univariateResults, cvResults] = ...
    analyze_utsw_singlefeature_histograms(finalCohortWorkbook, outputRoot)
% ANALYZE_UTSW_SINGLEFEATURE_HISTOGRAMS
% MATLAB R2019a compatible. No optional toolbox required.
%
% Extracts first-order histogram features from six image definitions:
%   T1, T1CE, T2, FLAIR, T2minusFLAIR, LogRatio
% in four regions:
%   WT, Core1mm, Core2mm, Core3mm
%
% Features:
%   Mean, SD, CV, Minimum, P05, P10, P25, Median, P75, P90, P95,
%   Maximum, IQR, Range90 (P95-P05), Skewness, KurtosisExcess,
%   MedianAbsoluteDeviation, Energy, Entropy
%
% Statistical analysis:
%   - group medians and IQRs
%   - Mann-Whitney U test and rank-biserial effect size
%   - Benjamini-Hochberg FDR across all tests
%   - raw AUC with co-deleted=1 and original feature direction
%   - stratified bootstrap 95% CI for raw AUC
%   - repeated stratified 5-fold x 20-repeat CV for each single feature,
%     adjusted for grade and log(WT volume)
%
% Direction is never selected from the full cohort for primary AUC.
% Logistic coefficient direction is learned inside each training fold.
%
% Default input:
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx
%
% Outputs:
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_SingleFeatureHistograms.xlsx
%   PATH_TO_OUTPUT_DIRECTORY\SingleFeatureHistogramFigures\

%% Settings
if nargin<1 || isempty(finalCohortWorkbook)
    finalCohortWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx';
end
if nargin<2 || isempty(outputRoot)
    outputRoot='PATH_TO_OUTPUT_DIRECTORY';
end
finalCohortWorkbook=char(finalCohortWorkbook);
outputRoot=char(outputRoot);
outputWorkbook=fullfile(outputRoot,'UTSW_SingleFeatureHistograms.xlsx');
figureRoot=fullfile(outputRoot,'SingleFeatureHistogramFigures');
versionText='1.0.1';runTime=datestr(now,31);

modalities={'T1','T1CE','T2','FLAIR','T2minusFLAIR','LogRatio'};
regions={'WT','Core1mm','Core2mm','Core3mm'};
featureNames={'Mean','SD','CV','Minimum','P05','P10','P25','Median', ...
    'P75','P90','P95','Maximum','IQR','Range90','Skewness', ...
    'KurtosisExcess','MedianAbsoluteDeviation','Energy','Entropy'};
primaryFeatures={'P05','Median','P95','IQR','Skewness','KurtosisExcess'};
primaryRegions={'WT','Core1mm'};
epsilonValue=1e-6;
entropyBins=64;
bootstrapIterations=2000;
nFolds=5;nRepeats=20;randomSeed=20261030;
rng(randomSeed,'twister');

if ~exist(finalCohortWorkbook,'file'),error('Input workbook not found:\n%s',finalCohortWorkbook);end
if ~exist(outputRoot,'dir'),mkdir(outputRoot);end
if ~exist(figureRoot,'dir'),mkdir(figureRoot);end

%% Manifest
M=readtable(finalCohortWorkbook,'Sheet','02_FinalManifest');
required={'SubjectID','FinalAnalysisReady','TumorGrade','Codel1p19q', ...
    'T1File','T1CEFile','T2File','FLAIRFile','FinalWTMap', ...
    'FinalNAWMMap','FinalDistanceMap','WTVolumeML'};
assertVariables(M,required,'02_FinalManifest');
M=M(logical(M.FinalAnalysisReady),:);
SubjectID=upperCellText(M.SubjectID);TumorGrade=double(M.TumorGrade);
Codel=lowerCellText(M.Codel1p19q);Outcome=strcmp(Codel,'co-deleted');
T1File=toCellText(M.T1File);T1CEFile=toCellText(M.T1CEFile);
T2File=toCellText(M.T2File);FLAIRFile=toCellText(M.FLAIRFile);
WTFile=toCellText(M.FinalWTMap);NAWMFile=toCellText(M.FinalNAWMMap);
DistanceFile=toCellText(M.FinalDistanceMap);WTVolumeML=double(M.WTVolumeML);
n=height(M);

%% Feature extraction in long format
nRows=n*numel(regions)*numel(modalities);
SSubject=cell(nRows,1);SRegion=cell(nRows,1);SModality=cell(nRows,1);
SOutcome=false(nRows,1);SGrade=nan(nRows,1);SWTVolume=nan(nRows,1);
SVoxelCount=nan(nRows,1);SStatus=repmat({'NOT_RUN'},nRows,1);SError=cell(nRows,1);
F=nan(nRows,numel(featureNames));row=0;

for s=1:n
    fprintf('[%3d/%3d] %s\n',s,n,SubjectID{s});base=row;
    try
        paths={T1File{s},T1CEFile{s},T2File{s},FLAIRFile{s},WTFile{s},NAWMFile{s},DistanceFile{s}};
        for p=1:numel(paths),if ~exist(paths{p},'file'),error('File not found: %s',paths{p});end,end
        T1=double(niftiread(T1File{s}));T1CE=double(niftiread(T1CEFile{s}));
        T2=double(niftiread(T2File{s}));FL=double(niftiread(FLAIRFile{s}));
        WT=niftiread(WTFile{s})>0;NAWM=niftiread(NAWMFile{s})>0;
        DIST=double(niftiread(DistanceFile{s}));
        if ~allSameSize({T1,T1CE,T2,FL,WT,NAWM,DIST}),error('Image size mismatch.');end
        wm={NAWM&isfinite(T1)&T1>0,NAWM&isfinite(T1CE)&T1CE>0, ...
            NAWM&isfinite(T2)&T2>0,NAWM&isfinite(FL)&FL>0};
        med=[median(T1(wm{1})),median(T1CE(wm{2})),median(T2(wm{3})),median(FL(wm{4}))];
        if any(~isfinite(med))||any(med<=0),error('Invalid NAWM median.');end
        nT1=T1/med(1);nT1CE=T1CE/med(2);nT2=T2/med(3);nFL=FL/med(4);
        diffMap=nT2-nFL;logMap=log((max(nT2,0)+epsilonValue)./(max(nFL,0)+epsilonValue));
        images={nT1,nT1CE,nT2,nFL,diffMap,logMap};
        masks={WT,WT&DIST>1,WT&DIST>2,WT&DIST>3};
        for r=1:numel(regions)
            for m=1:numel(modalities)
                row=row+1;values=images{m}(masks{r});values=values(isfinite(values));
                if isempty(values),error('Empty finite data: %s %s',regions{r},modalities{m});end
                SSubject{row}=SubjectID{s};SRegion{row}=regions{r};SModality{row}=modalities{m};
                SOutcome(row)=Outcome(s);SGrade(row)=TumorGrade(s);SWTVolume(row)=WTVolumeML(s);
                SVoxelCount(row)=numel(values);F(row,:)=firstOrderLocal(values,entropyBins);
                SStatus{row}='SUCCESS';
            end
        end
    catch ME
        row=base;
        for r=1:numel(regions),for m=1:numel(modalities)
            row=row+1;SSubject{row}=SubjectID{s};SRegion{row}=regions{r};SModality{row}=modalities{m};
            SOutcome(row)=Outcome(s);SGrade(row)=TumorGrade(s);SWTVolume(row)=WTVolumeML(s);
            SStatus{row}='FAILED';SError{row}=ME.message;
        end,end
    end
end

histogramFeatures=table(SSubject,SRegion,SModality,SVoxelCount,SOutcome,SGrade,SWTVolume,SStatus,SError, ...
    'VariableNames',{'SubjectID','Region','Modality','VoxelCount','CoDeleted','TumorGrade','WTVolumeML','Status','Error'});
for f=1:numel(featureNames),histogramFeatures.(featureNames{f})=F(:,f);end
if any(strcmp(histogramFeatures.Status,'FAILED'))
    bad=unique(histogramFeatures.SubjectID(strcmp(histogramFeatures.Status,'FAILED')));
    error('Feature extraction failed: %s',strjoin(bad,' | '));
end

%% Univariate analysis
nTests=numel(regions)*numel(modalities)*numel(featureNames);
Region=cell(nTests,1);Modality=cell(nTests,1);Feature=cell(nTests,1);
PrimaryAnalysis=false(nTests,1);NCo=zeros(nTests,1);NNon=zeros(nTests,1);
MedianCo=nan(nTests,1);Q1Co=nan(nTests,1);Q3Co=nan(nTests,1);
MedianNon=nan(nTests,1);Q1Non=nan(nTests,1);Q3Non=nan(nTests,1);
PValue=nan(nTests,1);RankBiserial=nan(nTests,1);RawAUC=nan(nTests,1);
RawAUC_CI_Lower=nan(nTests,1);RawAUC_CI_Upper=nan(nTests,1);Direction=cell(nTests,1);idx=0;
for r=1:numel(regions),for m=1:numel(modalities)
    rows=strcmp(histogramFeatures.Region,regions{r})&strcmp(histogramFeatures.Modality,modalities{m});
    out=logical(histogramFeatures.CoDeleted(rows));
    for f=1:numel(featureNames)
        idx=idx+1;Region{idx}=regions{r};Modality{idx}=modalities{m};Feature{idx}=featureNames{f};
        PrimaryAnalysis(idx)=ismember(regions{r},primaryRegions)&&ismember(featureNames{f},primaryFeatures);
        v=double(histogramFeatures.(featureNames{f})(rows));valid=isfinite(v);v=v(valid);y=out(valid);
        x1=v(y);x0=v(~y);NCo(idx)=numel(x1);NNon(idx)=numel(x0);
        MedianCo(idx)=median(x1);Q1Co(idx)=percentileLocal(x1,25);Q3Co(idx)=percentileLocal(x1,75);
        MedianNon(idx)=median(x0);Q1Non(idx)=percentileLocal(x0,25);Q3Non(idx)=percentileLocal(x0,75);
        [PValue(idx),U]=mannWhitneyP(x1,x0);RankBiserial(idx)=2*U/(numel(x1)*numel(x0))-1;
        [~,~,~,RawAUC(idx)]=rocLocal(y,v);boot=stratifiedBootstrapAUC(y,v,bootstrapIterations);
        RawAUC_CI_Lower(idx)=percentileLocal(boot,2.5);RawAUC_CI_Upper(idx)=percentileLocal(boot,97.5);
        if MedianCo(idx)>MedianNon(idx),Direction{idx}='Higher in co-deleted';
        elseif MedianCo(idx)<MedianNon(idx),Direction{idx}='Lower in co-deleted';else,Direction{idx}='Equal medians';end
    end
end,end
FDRQValue=bhFdr(PValue);ExploratorySeparationAUC=max(RawAUC,1-RawAUC);
univariateResults=table(Region,Modality,Feature,PrimaryAnalysis,NCo,NNon, ...
    MedianCo,Q1Co,Q3Co,MedianNon,Q1Non,Q3Non,PValue,FDRQValue,RankBiserial, ...
    RawAUC,RawAUC_CI_Lower,RawAUC_CI_Upper,Direction,ExploratorySeparationAUC);
univariateResults=sortrows(univariateResults,{'PrimaryAnalysis','FDRQValue'},{'descend','ascend'});

%% Repeated CV for every single feature + baseline
folds=makeRepeatedStratifiedFolds(Outcome,nFolds,nRepeats);
modelRows=1+nTests;ModelName=cell(modelRows,1);RegionCV=cell(modelRows,1);ModalityCV=cell(modelRows,1);FeatureCV=cell(modelRows,1);
PooledOOFAUC=nan(modelRows,1);MeanFoldAUC=nan(modelRows,1);SD_FoldAUC=nan(modelRows,1);
BrierScore=nan(modelRows,1);Sensitivity=nan(modelRows,1);Specificity=nan(modelRows,1);
CalibrationIntercept=nan(modelRows,1);CalibrationSlope=nan(modelRows,1);CVStatus=repmat({'NOT_RUN'},modelRows,1);
ModelName{1}='Baseline_Grade_Volume';RegionCV{1}='NA';ModalityCV{1}='Baseline';FeatureCV{1}='None';
model=1;
for r=1:numel(regions),for m=1:numel(modalities),for f=1:numel(featureNames)
    model=model+1;ModelName{model}=sprintf('%s_%s_%s',regions{r},modalities{m},featureNames{f});
    RegionCV{model}=regions{r};ModalityCV{model}=modalities{m};FeatureCV{model}=featureNames{f};
end,end,end

for model=1:modelRows
    fprintf('CV %d/%d %s\n',model,modelRows,ModelName{model});
    X=[double(TumorGrade==3),log(max(WTVolumeML,eps))];
    if model>1
        rows=strcmp(histogramFeatures.Region,RegionCV{model})&strcmp(histogramFeatures.Modality,ModalityCV{model});
        ids=upperCellText(histogramFeatures.SubjectID(rows));[found,ord]=ismember(SubjectID,ids);
        if ~all(found),error('Missing feature rows.');end;T=histogramFeatures(rows,:);T=T(ord,:);
        X=[X,double(T.(FeatureCV{model}))];
    end
    [PooledOOFAUC(model),MeanFoldAUC(model),SD_FoldAUC(model),BrierScore(model), ...
        Sensitivity(model),Specificity(model),CalibrationIntercept(model), ...
        CalibrationSlope(model),CVStatus{model}]=runCVLocal(X,Outcome,folds,nFolds,nRepeats);
end
baseline=PooledOOFAUC(1);DeltaAUCvsBaseline=PooledOOFAUC-baseline;
cvResults=table(ModelName,RegionCV,ModalityCV,FeatureCV,PooledOOFAUC, ...
    MeanFoldAUC,SD_FoldAUC,BrierScore,Sensitivity,Specificity, ...
    CalibrationIntercept,CalibrationSlope,DeltaAUCvsBaseline,CVStatus);
cvResults=sortrows(cvResults,'PooledOOFAUC','descend');

%% Figures and workbook
makeTopFigure(univariateResults,cvResults,figureRoot);
Metric={'Subjects';'Co-deleted';'Non co-deleted';'Histogram rows';'Features per image'; ...
    'Univariate tests';'Primary tests';'CV models';'Successful CV models'};
Count=[n;nnz(Outcome);nnz(~Outcome);height(histogramFeatures);numel(featureNames); ...
    nTests;nnz(univariateResults.PrimaryAnalysis);modelRows;nnz(strcmp(CVStatus,'SUCCESS'))];
summaryTable=table(Metric,Count);
Item={'Workbook';'Modalities';'Regions';'Primary features';'Primary regions'; ...
    'Raw AUC rule';'CV';'Skewness definition';'Kurtosis definition'; ...
    'Entropy definition';'Generated'};
Value={'UTSW_SingleFeatureHistograms.xlsx';strjoin(modalities,' | ');strjoin(regions,' | '); ...
    strjoin(primaryFeatures,' | ');strjoin(primaryRegions,' | '); ...
    'co-deleted=1, original feature direction retained'; ...
    sprintf('Repeated stratified %d-fold x %d repeats',nFolds,nRepeats); ...
    'Third standardized central moment';'Excess kurtosis: fourth standardized central moment minus 3'; ...
    sprintf('Shannon entropy from %d equal-width bins within each region',entropyBins);runTime};
readMe=table(Item,Value);
Setting={'CodeVersion';'RunTime';'InputWorkbook';'OutputWorkbook'; ...
    'FigureRoot';'Modalities';'Regions';'FeatureNames';'PrimaryFeatures'; ...
    'PrimaryRegions';'EntropyBins';'BootstrapIterations';'Folds'; ...
    'Repeats';'RandomSeed';'Epsilon'};
SettingValue={versionText;runTime;finalCohortWorkbook;outputWorkbook; ...
    figureRoot;strjoin(modalities,' | ');strjoin(regions,' | '); ...
    strjoin(featureNames,' | ');strjoin(primaryFeatures,' | '); ...
    strjoin(primaryRegions,' | ');num2str(entropyBins); ...
    num2str(bootstrapIterations);num2str(nFolds);num2str(nRepeats); ...
    num2str(randomSeed);num2str(epsilonValue)};
settingsTable=table(Setting,SettingValue);

if exist(outputWorkbook,'file'),try,delete(outputWorkbook);catch ME,error('Close output workbook. %s',ME.message);end,end
writetable(readMe,outputWorkbook,'Sheet','00_ReadMe');writetable(summaryTable,outputWorkbook,'Sheet','01_Summary');
writetable(histogramFeatures,outputWorkbook,'Sheet','02_HistogramFeatures');
writetable(univariateResults,outputWorkbook,'Sheet','03_Univariate');writetable(cvResults,outputWorkbook,'Sheet','04_CVModels');
writetable(settingsTable,outputWorkbook,'Sheet','05_Settings');
try,formatWorkbook(outputWorkbook);catch ME,warning('Formatting skipped: %s',ME.message);end
fprintf('\nWorkbook: %s\n',outputWorkbook);
end

%% Feature functions
function f=firstOrderLocal(x,nBins)
x=double(x(:));x=x(isfinite(x));mu=mean(x);sd=std(x,0);med=median(x);
p05=percentileLocal(x,5);p10=percentileLocal(x,10);p25=percentileLocal(x,25);
p75=percentileLocal(x,75);p90=percentileLocal(x,90);p95=percentileLocal(x,95);
if sd>0,sk=mean(((x-mu)/sd).^3);ku=mean(((x-mu)/sd).^4)-3;cv=sd/max(abs(mu),eps);else,sk=0;ku=0;cv=0;end
mad=median(abs(x-med));energy=mean(x.^2);entropyValue=entropyLocal(x,nBins);
f=[mu,sd,cv,min(x),p05,p10,p25,med,p75,p90,p95,max(x),p75-p25,p95-p05,sk,ku,mad,energy,entropyValue];
end
function e=entropyLocal(x,nBins)
lo=min(x);hi=max(x);if hi<=lo,e=0;return;end;edges=linspace(lo,hi,nBins+1);counts=histc(x,edges);counts(end-1)=counts(end-1)+counts(end);counts=counts(1:end-1);p=counts/sum(counts);p=p(p>0);e=-sum(p.*log2(p));
end

%% CV helpers
function [auc,meanAuc,sdAuc,brier,sens,spec,calI,calS,status]=runCVLocal(X,y,folds,K,R)
prob=[];obs=[];cls=[];foldAUC=[];ci=[];cs=[];status='SUCCESS';
try
for r=1:R,for k=1:K,test=folds(:,r)==k;train=~test;[Xt,Xv]=standardizeTrainTest(X(train,:),X(test,:),3);[b,~,ok]=logisticIRLSLocal(Xt,double(y(train)));if ~ok,error('No convergence');end;pt=logisticPredictLocal(Xt,b);pv=logisticPredictLocal(Xv,b);thr=youdenThresholdLocal(y(train),pt);cl=pv>=thr;[~,~,~,a]=rocLocal(y(test),pv);foldAUC(end+1,1)=a;[a0,a1]=calibrationLocal(y(test),pv);ci(end+1,1)=a0;cs(end+1,1)=a1;prob=[prob;pv];obs=[obs;y(test)];cls=[cls;cl];end,end
[~,~,~,auc]=rocLocal(obs,prob);meanAuc=mean(foldAUC);sdAuc=std(foldAUC,0);brier=mean((prob-double(obs)).^2);sens=sum(cls&obs)/nnz(obs);spec=sum(~cls&~obs)/nnz(~obs);calI=mean(ci(isfinite(ci)));calS=mean(cs(isfinite(cs)));
catch ME,auc=NaN;meanAuc=NaN;sdAuc=NaN;brier=NaN;sens=NaN;spec=NaN;calI=NaN;calS=NaN;status=ME.message;end
end
function folds=makeRepeatedStratifiedFolds(y,K,R),n=numel(y);folds=zeros(n,R);for r=1:R,p=find(y);q=find(~y);p=p(randperm(numel(p)));q=q(randperm(numel(q)));folds(p,r)=mod((0:numel(p)-1)',K)+1;folds(q,r)=mod((0:numel(q)-1)',K)+1;end,end
function [A,B]=standardizeTrainTest(A,B,startCol),for c=startCol:size(A,2),mu=mean(A(:,c));sd=std(A(:,c),0);if ~isfinite(sd)||sd==0,sd=1;end;B(:,c)=(B(:,c)-mu)/sd;A(:,c)=(A(:,c)-mu)/sd;end;A=[ones(size(A,1),1),A];B=[ones(size(B,1),1),B];end
function t=youdenThresholdLocal(y,s),[fpr,tpr,th]=rocLocal(y,s);[~,i]=max(tpr-fpr);t=th(i);if isinf(t),t=median(s);end,end
function [a,b]=calibrationLocal(y,p),p=min(max(p,1e-6),1-1e-6);X=[ones(numel(p),1),log(p./(1-p))];[q,~,ok]=logisticIRLSLocal(X,double(y));if ok,a=q(1);b=q(2);else,a=NaN;b=NaN;end,end
function [b,se,ok]=logisticIRLSLocal(X,y),b=zeros(size(X,2),1);ok=false;for it=1:100,eta=max(min(X*b,35),-35);p=1./(1+exp(-eta));w=max(p.*(1-p),1e-8);z=eta+(y-p)./w;H=(X'.*w')*X+1e-8*eye(size(X,2));bn=H\((X'.*w')*z);if max(abs(bn-b))<1e-8,b=bn;ok=true;break;end;b=bn;end;eta=max(min(X*b,35),-35);p=1./(1+exp(-eta));w=max(p.*(1-p),1e-8);se=sqrt(max(diag(pinv((X'.*w')*X+1e-8*eye(size(X,2)))),0));end
function p=logisticPredictLocal(X,b),e=max(min(X*b,35),-35);p=1./(1+exp(-e));end

%% Statistics helpers
function boot=stratifiedBootstrapAUC(y,s,B),pos=find(y);neg=find(~y);boot=nan(B,1);for b=1:B,idx=[pos(randi(numel(pos),numel(pos),1));neg(randi(numel(neg),numel(neg),1))];[~,~,~,boot(b)]=rocLocal(y(idx),s(idx));end,end
function [p,U]=mannWhitneyP(x,y),n1=numel(x);n2=numel(y);z=[x(:);y(:)];r=averageRanksLocal(z);U=sum(r(1:n1))-n1*(n1+1)/2;N=n1+n2;[~,~,g]=unique(z);c=accumarray(g,1);v=n1*n2/12*((N+1)-sum(c.^3-c)/(N*(N-1)));mu=n1*n2/2;if v<=0,p=1;else,if U>mu,cc=.5;elseif U<mu,cc=-.5;else,cc=0;end;p=erfc(abs((U-mu-cc)/sqrt(v))/sqrt(2));end,end
function r=averageRanksLocal(x),[s,o]=sort(x);rr=zeros(size(s));i=1;while i<=numel(s),j=i;while j<numel(s)&&s(j+1)==s(i),j=j+1;end;rr(i:j)=(i+j)/2;i=j+1;end;r=zeros(size(x));r(o)=rr;end
function [fpr,tpr,th,auc]=rocLocal(y,s),y=logical(y(:));s=s(:);[ss,o]=sort(s,'descend');yy=y(o);P=nnz(y);N=nnz(~y);st=find([true;diff(ss)~=0]);en=[st(2:end)-1;numel(ss)];tp=cumsum(yy);fp=cumsum(~yy);tpr=[0;tp(en)/P;1];fpr=[0;fp(en)/N;1];th=[Inf;ss(en);-Inf];auc=trapz(fpr,tpr);end
function q=bhFdr(p),[sp,o]=sort(p);m=numel(p);a=sp.*m./(1:m)';for i=m-1:-1:1,a(i)=min(a(i),a(i+1));end;a=min(a,1);q=nan(size(p));q(o)=a;end
function q=percentileLocal(x,p),x=sort(x(isfinite(x)));r=1+(numel(x)-1)*p/100;l=floor(r);h=ceil(r);if l==h,q=x(l);else,q=x(l)+(r-l)*(x(h)-x(l));end,end

%% I/O and figures
function makeTopFigure(U,C,folder),fig=figure('Visible','off','Color','w','Position',[100 100 1300 700]);subplot(1,2,1);u=U(U.PrimaryAnalysis,:);u=sortrows(u,'FDRQValue');n=min(20,height(u));barh(u.ExploratorySeparationAUC(1:n));set(gca,'YTick',1:n,'YTickLabel',strcat(u.Region(1:n),'_',u.Modality(1:n),'_',u.Feature(1:n)),'TickLabelInterpreter','none');xlim([.45 1]);title('Top primary histogram features');subplot(1,2,2);c=C(strcmp(C.CVStatus,'SUCCESS'),:);n=min(20,height(c));barh(c.PooledOOFAUC(1:n));set(gca,'YTick',1:n,'YTickLabel',c.ModelName(1:n),'TickLabelInterpreter','none');xlim([.4 1]);title('Top repeated-CV models');print(fig,fullfile(folder,'Histogram_Feature_Summary.png'),'-dpng','-r160');close(fig);end
function ok=allSameSize(a),ok=true;z=size(a{1});for i=2:numel(a),if ~isequal(size(a{i}),z),ok=false;return;end,end,end
function assertVariables(T,n,s),for i=1:numel(n),if ~ismember(n{i},T.Properties.VariableNames),error('Column %s missing from %s',n{i},s);end,end,end
function x=toCellText(v),if iscell(v),x=v;elseif isstring(v)||iscategorical(v),x=cellstr(v);else,x=cellstr(string(v));end;end
function x=upperCellText(v),x=toCellText(v);for i=1:numel(x),x{i}=upper(char(x{i}));end,end
function x=lowerCellText(v),x=toCellText(v);for i=1:numel(x),x{i}=lower(strtrim(char(x{i})));end,end
function formatWorkbook(path),if ~ispc,return;end;xl=actxserver('Excel.Application');xl.DisplayAlerts=false;wb=xl.Workbooks.Open(path);for i=1:wb.Worksheets.Count,ws=wb.Worksheets.Item(i);u=ws.UsedRange;ws.Rows.Item(1).Font.Bold=true;ws.Rows.Item(1).Interior.Color=hex2dec('D9EAF7');u.Columns.AutoFit;for c=1:u.Columns.Count,if ws.Columns.Item(c).ColumnWidth>55,ws.Columns.Item(c).ColumnWidth=55;end,end;ws.Activate;xl.ActiveWindow.SplitRow=1;xl.ActiveWindow.FreezePanes=true;u.AutoFilter;end;wb.Save;wb.Close(false);xl.Quit;end
