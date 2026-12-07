function [tailFeatures, groupResults, cvResults] = ...
    analyze_utsw_core3mm_t1ce_tail(finalCohortWorkbook, outputRoot)
% ANALYZE_UTSW_CORE3MM_T1CE_TAIL
% MATLAB R2019a compatible. No Statistics Toolbox required.
%
% Primary goal
%   Characterize the spatial distribution of the upper T1CE tail inside
%   Core3mm, motivated by the preceding histogram analysis.
%
% Definitions
%   Core3mm       = final WT voxels with inward boundary distance > 3 mm.
%   P90 tail      = Core3mm voxels >= subject-specific Core3mm T1CE P90.
%   P95 tail      = Core3mm voxels >= subject-specific Core3mm T1CE P95.
%   T1CE values   = raw T1CE divided by the final NAWM median.
%
% Extracted spatial features for P90 and P95 tails
%   VoxelCount, VolumeML, FractionOfCore3mm, FractionOfWT,
%   ComponentCount, LargestComponentVoxelCount,
%   LargestComponentFraction, SecondLargestComponentFraction,
%   MedianBoundaryDistanceMM, P90BoundaryDistanceMM,
%   MeanDistanceToCoreCentroidMM, SpatialDispersionMM,
%   BoundingBoxOccupancy, Core2OverlapFraction, Core3DeepFraction,
%   InterfaceVoxelCount, InterfaceFraction, P95WithinP90Fraction.
%
% Outputs
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx
%   PATH_TO_OUTPUT_DIRECTORY\Core3mmT1CETailMaps\BTxxxx\
%       core3mm_mask.nii.gz
%       t1ce_p90_tail.nii.gz
%       t1ce_p95_tail.nii.gz
%       core3mm_t1ce_tail_qc.png
%
% Statistical analyses
%   Mann-Whitney U, FDR, raw AUC, bootstrap CI, and repeated stratified
%   5-fold x 20-repeat CV adjusted for grade and log(WT volume).

%% Settings
if nargin<1 || isempty(finalCohortWorkbook)
    finalCohortWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx';
end
if nargin<2 || isempty(outputRoot)
    outputRoot='PATH_TO_OUTPUT_DIRECTORY';
end
finalCohortWorkbook=char(finalCohortWorkbook);outputRoot=char(outputRoot);
outputWorkbook=fullfile(outputRoot,'UTSW_Core3mmT1CETail.xlsx');
mapRoot=fullfile(outputRoot,'Core3mmT1CETailMaps');
versionText='1.0.0';runTime=datestr(now,31);
bootstrapIterations=2000;nFolds=5;nRepeats=20;randomSeed=20261030;
rng(randomSeed,'twister');
if ~exist(finalCohortWorkbook,'file'),error('Input workbook not found.');end
if ~exist(mapRoot,'dir'),mkdir(mapRoot);end
if exist('bwconncomp','file')~=2 || exist('imdilate','file')~=2
    error('Image Processing Toolbox is required for spatial features.');
end

%% Cohort
M=readtable(finalCohortWorkbook,'Sheet','02_FinalManifest');
req={'SubjectID','FinalAnalysisReady','TumorGrade','Codel1p19q','T1CEFile', ...
    'FinalWTMap','FinalNAWMMap','FinalDistanceMap','WTVolumeML'};
assertVariables(M,req,'02_FinalManifest');M=M(logical(M.FinalAnalysisReady),:);
SubjectID=upperCellText(M.SubjectID);Grade=double(M.TumorGrade);
Codel=lowerCellText(M.Codel1p19q);Outcome=strcmp(Codel,'co-deleted');
T1CEFile=toCellText(M.T1CEFile);WTFile=toCellText(M.FinalWTMap);
NAWMFile=toCellText(M.FinalNAWMMap);DistFile=toCellText(M.FinalDistanceMap);
WTVolumeML=double(M.WTVolumeML);n=height(M);

featureNames={'Core3mmVoxelCount','Core3mmVolumeML','Core3mmT1CEP90','Core3mmT1CEP95', ...
'P90VoxelCount','P90VolumeML','P90FractionCore3mm','P90FractionWT','P90ComponentCount', ...
'P90LargestComponentFraction','P90SecondLargestComponentFraction','P90MedianBoundaryDistanceMM', ...
'P90P90BoundaryDistanceMM','P90MeanDistanceToCoreCentroidMM','P90SpatialDispersionMM', ...
'P90BoundingBoxOccupancy','P90Core2OverlapFraction','P90DeepCoreFraction','P90InterfaceFraction', ...
'P95VoxelCount','P95VolumeML','P95FractionCore3mm','P95FractionWT','P95ComponentCount', ...
'P95LargestComponentFraction','P95SecondLargestComponentFraction','P95MedianBoundaryDistanceMM', ...
'P95P90BoundaryDistanceMM','P95MeanDistanceToCoreCentroidMM','P95SpatialDispersionMM', ...
'P95BoundingBoxOccupancy','P95Core2OverlapFraction','P95DeepCoreFraction','P95InterfaceFraction', ...
'P95WithinP90Fraction'};
F=nan(n,numel(featureNames));Status=repmat({'NOT_RUN'},n,1);Error=cell(n,1);
P90MapPath=cell(n,1);P95MapPath=cell(n,1);QCPath=cell(n,1);

for s=1:n
 fprintf('[%3d/%3d] %s\n',s,n,SubjectID{s});
 try
  info=niftiinfo(T1CEFile{s});T=double(niftiread(T1CEFile{s}));WT=niftiread(WTFile{s})>0;
  N=niftiread(NAWMFile{s})>0;D=double(niftiread(DistFile{s}));
  if ~isequal(size(T),size(WT),size(N),size(D)),error('Size mismatch.');end
  wm=N&isfinite(T)&T>0;if nnz(wm)<1000,error('Insufficient NAWM.');end
  Tn=T/median(T(wm));core3=WT&D>3&isfinite(Tn);core2=WT&D>2;
  if nnz(core3)<100,error('Core3mm too small.');end
  vals=Tn(core3);p90=percentileLocal(vals,90);p95=percentileLocal(vals,95);
  tail90=core3&Tn>=p90;tail95=core3&Tn>=p95;
  vox=double(info.PixelDimensions(1:3));vv=prod(vox);
  a90=spatialTailFeatures(tail90,core3,core2,WT,D,vox);
  a95=spatialTailFeatures(tail95,core3,core2,WT,D,vox);
  F(s,:)=[nnz(core3),nnz(core3)*vv/1000,p90,p95,a90,a95,nnz(tail95&tail90)/max(nnz(tail90),1)];
  out=fullfile(mapRoot,SubjectID{s});if ~exist(out,'dir'),mkdir(out);end
  P90MapPath{s}=fullfile(out,'t1ce_p90_tail.nii.gz');P95MapPath{s}=fullfile(out,'t1ce_p95_tail.nii.gz');
  QCPath{s}=fullfile(out,'core3mm_t1ce_tail_qc.png');
  writeNiftiCompatible(uint8(core3),fullfile(out,'core3mm_mask.nii'),info,'uint8');
  writeNiftiCompatible(uint8(tail90),fullfile(out,'t1ce_p90_tail.nii'),info,'uint8');
  writeNiftiCompatible(uint8(tail95),fullfile(out,'t1ce_p95_tail.nii'),info,'uint8');
  saveQC(QCPath{s},Tn,core3,tail90,tail95,SubjectID{s},p90,p95);
  Status{s}='SUCCESS';
 catch ME,Status{s}='FAILED';Error{s}=ME.message;fprintf(' FAILED %s\n',ME.message);end
end

tailFeatures=table(SubjectID,Grade,Codel,Outcome,WTVolumeML,Status,Error,P90MapPath,P95MapPath,QCPath);
for f=1:numel(featureNames),tailFeatures.(featureNames{f})=F(:,f);end
if any(strcmp(Status,'FAILED')),error('Failed subjects: %s',strjoin(SubjectID(strcmp(Status,'FAILED')),' | '));end

%% Univariate
m=numel(featureNames);Feature=featureNames';NCo=zeros(m,1);NNon=zeros(m,1);
MedianCo=nan(m,1);MedianNon=nan(m,1);PValue=nan(m,1);RankBiserial=nan(m,1);
RawAUC=nan(m,1);RawAUC_CI_Lower=nan(m,1);RawAUC_CI_Upper=nan(m,1);Direction=cell(m,1);
for f=1:m
 v=F(:,f);ok=isfinite(v);v=v(ok);y=Outcome(ok);x1=v(y);x0=v(~y);
 NCo(f)=numel(x1);NNon(f)=numel(x0);MedianCo(f)=median(x1);MedianNon(f)=median(x0);
 [PValue(f),U]=mannWhitneyP(x1,x0);RankBiserial(f)=2*U/(numel(x1)*numel(x0))-1;
 [~,~,~,RawAUC(f)]=rocLocal(y,v);b=stratifiedBootstrapAUC(y,v,bootstrapIterations);
 RawAUC_CI_Lower(f)=percentileLocal(b,2.5);RawAUC_CI_Upper(f)=percentileLocal(b,97.5);
 if MedianCo(f)>MedianNon(f),Direction{f}='Higher in co-deleted';elseif MedianCo(f)<MedianNon(f),Direction{f}='Lower in co-deleted';else,Direction{f}='Equal';end
end
FDRQValue=bhFdr(PValue);ExploratorySeparationAUC=max(RawAUC,1-RawAUC);
groupResults=table(Feature,NCo,NNon,MedianCo,MedianNon,PValue,FDRQValue, ...
 RankBiserial,RawAUC,RawAUC_CI_Lower,RawAUC_CI_Upper,Direction,ExploratorySeparationAUC);
groupResults=sortrows(groupResults,'FDRQValue');

%% CV
folds=makeRepeatedStratifiedFolds(Outcome,nFolds,nRepeats);
ModelName=[{'Baseline_Grade_Volume'};featureNames'];PooledOOFAUC=nan(m+1,1);MeanFoldAUC=nan(m+1,1);
BrierScore=nan(m+1,1);Sensitivity=nan(m+1,1);Specificity=nan(m+1,1);CalibrationSlope=nan(m+1,1);CVStatus=cell(m+1,1);
for model=1:m+1
 X=[double(Grade==3),log(max(WTVolumeML,eps))];if model>1,X=[X,F(:,model-1)];end
 [PooledOOFAUC(model),MeanFoldAUC(model),BrierScore(model),Sensitivity(model),Specificity(model),CalibrationSlope(model),CVStatus{model}]=runCV(X,Outcome,folds,nFolds,nRepeats);
end
base=PooledOOFAUC(1);DeltaAUCvsBaseline=PooledOOFAUC-base;
cvResults=table(ModelName,PooledOOFAUC,MeanFoldAUC,BrierScore,Sensitivity,Specificity,CalibrationSlope,DeltaAUCvsBaseline,CVStatus);
cvResults=sortrows(cvResults,'PooledOOFAUC','descend');

%% Workbook
Metric={'Subjects';'Successful subjects';'Extracted spatial features';'CV models'};
Count=[n;nnz(strcmp(Status,'SUCCESS'));m;m+1];summaryTable=table(Metric,Count);
Item={'Workbook';'Primary candidate';'Sensitivity candidate';'Core definition';'P90 definition';'P95 definition';'Generated'};
Value={'UTSW_Core3mmT1CETail.xlsx';'Core3mm T1CE P90';'Core3mm T1CE P95'; ...
 'Final WT inward boundary distance >3 mm';'Within-subject Core3mm T1CE 90th percentile'; ...
 'Within-subject Core3mm T1CE 95th percentile';runTime};readMe=table(Item,Value);
if exist(outputWorkbook,'file'),delete(outputWorkbook);end
writetable(readMe,outputWorkbook,'Sheet','00_ReadMe');writetable(summaryTable,outputWorkbook,'Sheet','01_Summary');
writetable(tailFeatures,outputWorkbook,'Sheet','02_SubjectFeatures');writetable(groupResults,outputWorkbook,'Sheet','03_GroupComparison');
writetable(cvResults,outputWorkbook,'Sheet','04_CVModels');
fprintf('Workbook: %s\n',outputWorkbook);
end

function a=spatialTailFeatures(mask,core3,core2,WT,D,vox)
n=nnz(mask);cc=bwconncomp(mask,26);sizes=sort(cellfun(@numel,cc.PixelIdxList),'descend');
if isempty(sizes),largest=0;second=0;else,largest=sizes(1)/n;if numel(sizes)>1,second=sizes(2)/n;else,second=0;end,end
[r,c,z]=ind2sub(size(mask),find(mask));xyz=[r*vox(1),c*vox(2),z*vox(3)];cent=mean(xyz,1);dist=sqrt(sum((xyz-cent).^2,2));
[rc,ccol,zc]=ind2sub(size(core3),find(core3));coreCent=mean([rc*vox(1),ccol*vox(2),zc*vox(3)],1);distCore=sqrt(sum((xyz-coreCent).^2,2));
bbox=[max(r)-min(r)+1,max(c)-min(c)+1,max(z)-min(z)+1];occup=n/prod(bbox);
se=strel('arbitrary',ones(3,3,3));boundary=mask&imdilate(~mask,se);interface=nnz(boundary);
a=[n,n*prod(vox)/1000,n/max(nnz(core3),1),n/max(nnz(WT),1),cc.NumObjects,largest,second, ...
 median(D(mask)),percentileLocal(D(mask),90),mean(distCore),sqrt(mean(dist.^2)),occup, ...
 nnz(mask&core2)/max(n,1),nnz(mask&D>5)/max(n,1),interface/max(n,1)];
end
function saveQC(path,T,core,p90,p95,sid,v90,v95),score=squeeze(sum(sum(core,1),2));[~,z]=max(score);fig=figure('Visible','off','Color','w','Position',[50 50 1500 500]);subplot(1,3,1);imagesc(T(:,:,z));axis image off;colormap gray;hold on;contour(core(:,:,z),[.5 .5],'c');title(sprintf('%s Core3mm z=%d',sid,z),'Interpreter','none');subplot(1,3,2);imagesc(T(:,:,z));axis image off;hold on;contour(p90(:,:,z),[.5 .5],'y','LineWidth',1.5);title(sprintf('P90 tail threshold %.3f',v90));subplot(1,3,3);imagesc(T(:,:,z));axis image off;hold on;contour(p95(:,:,z),[.5 .5],'r','LineWidth',1.5);title(sprintf('P95 tail threshold %.3f',v95));print(fig,path,'-dpng','-r140');close(fig);end
function writeNiftiCompatible(data,path,info,type),infoOut=info;try,infoOut.Datatype=type;infoOut.BitsPerPixel=8;catch,end;try,niftiwrite(data,path,infoOut,'Compressed',true);catch,niftiwrite(data,path,'Compressed',true);end,end
function [auc,ma,brier,se,sp,cal,status]=runCV(X,y,folds,K,R),pr=[];ob=[];cl=[];aa=[];cs=[];status='SUCCESS';try,for r=1:R,for k=1:K,te=folds(:,r)==k;tr=~te;[A,B]=stdTrain(X(tr,:),X(te,:),3);[b,ok]=irls(A,double(y(tr)));if ~ok,error('No convergence');end;pt=pred(A,b);pv=pred(B,b);thr=youden(y(tr),pt);class=pv>=thr;[~,~,~,a]=rocLocal(y(te),pv);aa(end+1)=a;[~,s]=calib(y(te),pv);cs(end+1)=s;pr=[pr;pv];ob=[ob;y(te)];cl=[cl;class];end,end;[~,~,~,auc]=rocLocal(ob,pr);ma=mean(aa);brier=mean((pr-double(ob)).^2);se=sum(cl&ob)/nnz(ob);sp=sum(~cl&~ob)/nnz(~ob);cal=mean(cs(isfinite(cs)));catch ME,auc=NaN;ma=NaN;brier=NaN;se=NaN;sp=NaN;cal=NaN;status=ME.message;end,end
function [A,B]=stdTrain(A,B,c0),for c=c0:size(A,2),m=mean(A(:,c));s=std(A(:,c));if s==0,s=1;end;A(:,c)=(A(:,c)-m)/s;B(:,c)=(B(:,c)-m)/s;end;A=[ones(size(A,1),1),A];B=[ones(size(B,1),1),B];end
function [b,ok]=irls(X,y),b=zeros(size(X,2),1);ok=false;for i=1:100,e=max(min(X*b,35),-35);p=1./(1+exp(-e));w=max(p.*(1-p),1e-8);z=e+(y-p)./w;H=(X'.*w')*X+1e-8*eye(size(X,2));bn=H\((X'.*w')*z);if max(abs(bn-b))<1e-8,b=bn;ok=true;break;end;b=bn;end,end
function p=pred(X,b),e=max(min(X*b,35),-35);p=1./(1+exp(-e));end
function t=youden(y,s),[fpr,tpr,th]=rocLocal(y,s);[~,i]=max(tpr-fpr);t=th(i);if isinf(t),t=median(s);end,end
function [a,s]=calib(y,p),p=min(max(p,1e-6),1-1e-6);[b,ok]=irls([ones(numel(p),1),log(p./(1-p))],double(y));if ok,a=b(1);s=b(2);else,a=NaN;s=NaN;end,end
function f=makeRepeatedStratifiedFolds(y,K,R),f=zeros(numel(y),R);for r=1:R,p=find(y);q=find(~y);p=p(randperm(numel(p)));q=q(randperm(numel(q)));f(p,r)=mod((0:numel(p)-1)',K)+1;f(q,r)=mod((0:numel(q)-1)',K)+1;end,end
function b=stratifiedBootstrapAUC(y,s,B),p=find(y);q=find(~y);b=nan(B,1);for i=1:B,j=[p(randi(numel(p),numel(p),1));q(randi(numel(q),numel(q),1))];[~,~,~,b(i)]=rocLocal(y(j),s(j));end,end
function [p,U]=mannWhitneyP(x,y),n1=numel(x);n2=numel(y);z=[x(:);y(:)];r=avgRanks(z);U=sum(r(1:n1))-n1*(n1+1)/2;N=n1+n2;[~,~,g]=unique(z);c=accumarray(g,1);v=n1*n2/12*((N+1)-sum(c.^3-c)/(N*(N-1)));mu=n1*n2/2;p=erfc(abs((U-mu)/sqrt(v))/sqrt(2));end
function r=avgRanks(x),[s,o]=sort(x);rr=zeros(size(s));i=1;while i<=numel(s),j=i;while j<numel(s)&&s(j+1)==s(i),j=j+1;end;rr(i:j)=(i+j)/2;i=j+1;end;r=zeros(size(x));r(o)=rr;end
function [fpr,tpr,th,auc]=rocLocal(y,s),y=logical(y(:));[ss,o]=sort(s(:),'descend');yy=y(o);P=nnz(y);N=nnz(~y);st=find([true;diff(ss)~=0]);en=[st(2:end)-1;numel(ss)];tp=cumsum(yy);fp=cumsum(~yy);tpr=[0;tp(en)/P;1];fpr=[0;fp(en)/N;1];th=[Inf;ss(en);-Inf];auc=trapz(fpr,tpr);end
function q=bhFdr(p),[s,o]=sort(p);m=numel(p);a=s.*m./(1:m)';for i=m-1:-1:1,a(i)=min(a(i),a(i+1));end;q=nan(size(p));q(o)=min(a,1);end
function q=percentileLocal(x,p),x=sort(x(isfinite(x)));r=1+(numel(x)-1)*p/100;l=floor(r);h=ceil(r);if l==h,q=x(l);else,q=x(l)+(r-l)*(x(h)-x(l));end,end
function assertVariables(T,n,s),for i=1:numel(n),if ~ismember(n{i},T.Properties.VariableNames),error('%s missing from %s',n{i},s);end,end,end
function x=toCellText(v),if iscell(v),x=v;elseif isstring(v)||iscategorical(v),x=cellstr(v);else,x=cellstr(string(v));end,end
function x=upperCellText(v),x=toCellText(v);for i=1:numel(x),x{i}=upper(char(x{i}));end,end
function x=lowerCellText(v),x=toCellText(v);for i=1:numel(x),x{i}=lower(strtrim(char(x{i})));end,end
