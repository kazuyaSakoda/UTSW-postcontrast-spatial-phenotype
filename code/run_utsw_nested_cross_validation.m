function results = run_utsw_nested_cross_validation( ...
    finalCohortWorkbook, histogramWorkbook, tailWorkbook, outputWorkbook)
% RUN_UTSW_NESTED_CROSS_VALIDATION
% MATLAB R2019a compatible.
%
% Purpose
% -------
% Addresses reviewer concern that 456 feature-image-region combinations
% were screened before model evaluation in the same cohort.
%
% This script performs two complementary analyses:
%
% Analysis A: fully nested histogram-screening pipeline
%   Outer loop: repeated stratified 5-fold CV x 20 repeats.
%   Inner loop: stratified 5-fold CV x 3 repeats within each outer-training
%               set. All 456 histogram candidates are ranked only within
%               the outer-training set. The selected candidate is then
%               refitted in the complete outer-training set and evaluated
%               once in the held-out outer-test fold.
%
% Analysis B: conditional nested spatial-feature analysis
%   Core3mm T1CE P90 is treated as a fixed anchor phenotype. Within each
%   outer-training set, one eligible spatial feature is selected from the
%   upper-tail feature set by inner CV. The outer model includes baseline
%   covariates, fixed Core3mm T1CE P90, and the selected spatial feature.
%   This analysis quantifies optimism from spatial-feature selection,
%   conditional on the previously identified P90 anchor.
%
% Important interpretation
% ------------------------
% Analysis A is a true nested estimate of the 456-candidate histogram
% discovery pipeline. Analysis B is nested for spatial-feature selection
% but is conditional on the Core3mm T1CE P90 anchor; it is not a fully
% nested recreation of both discovery stages. This distinction must be
% stated in the revised manuscript and response letter.
%
% Inputs (defaults)
% -----------------
% finalCohortWorkbook:
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx
% histogramWorkbook:
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_SingleFeatureHistograms.xlsx
% tailWorkbook:
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx
% outputWorkbook:
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_NestedCrossValidation.xlsx
%
% Output sheets
% -------------
% 00_Config
% 01_SubjectPredictions
% 02_Performance
% 03_HistSelectionFrequency
% 04_SpatialSelectionFrequency
% 05_OuterFoldResults
% 06_PairedBootstrap
%
% No automated imputation is performed. Candidates with non-finite values
% in an outer-training set are ineligible in that fold. The finalized
% feature tables are expected to contain finite values for all test cases.

%% Defaults and configuration
if nargin < 1 || isempty(finalCohortWorkbook)
    finalCohortWorkbook = ...
        'PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx';
end
if nargin < 2 || isempty(histogramWorkbook)
    histogramWorkbook = ...
        'PATH_TO_OUTPUT_DIRECTORY\UTSW_SingleFeatureHistograms.xlsx';
end
if nargin < 3 || isempty(tailWorkbook)
    tailWorkbook = ...
        'PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx';
end
if nargin < 4 || isempty(outputWorkbook)
    outputWorkbook = ...
        'PATH_TO_OUTPUT_DIRECTORY\UTSW_NestedCrossValidation.xlsx';
end

cfg.RandomSeed = 20261203;
cfg.OuterFolds = 5;
cfg.OuterRepeats = 20;
cfg.InnerFolds = 5;
cfg.InnerRepeats = 3;
cfg.MaxIRLSIterations = 100;
cfg.IRLSTolerance = 1e-8;
cfg.RidgeEpsilon = 1e-8;
cfg.BootstrapReplicates = 5000;
cfg.UseParallel = true;
parallelUsed = false;
if cfg.UseParallel && license('test','Distrib_Computing_Toolbox')
    try
        pool = gcp('nocreate');
        if isempty(pool), parpool('local'); end
        parallelUsed = true;
    catch ME
        warning('Parallel pool unavailable; using serial loops: %s',ME.message);
    end
end

required = {finalCohortWorkbook,histogramWorkbook,tailWorkbook};
for i=1:numel(required)
    if ~exist(required{i},'file')
        error('Required file not found:\n%s',required{i});
    end
end
rng(cfg.RandomSeed,'twister');

%% Read and align cohort
finalSheet = chooseSheet(finalCohortWorkbook, ...
    {'02_FinalManifest','03_IncludedCases'});
F = readtable(finalCohortWorkbook,'Sheet',finalSheet);
if ismember('FinalAnalysisReady',F.Properties.VariableNames)
    F = F(logical(F.FinalAnalysisReady),:);
end
F.SubjectID = upperCellText(F.SubjectID);

if ~ismember('TumorGrade',F.Properties.VariableNames)
    error('TumorGrade was not found in the final cohort workbook.');
end
if ~ismember('WTVolumeML',F.Properties.VariableNames)
    error('WTVolumeML was not found in the final cohort workbook.');
end
if ~ismember('Codel1p19q',F.Properties.VariableNames)
    error('Codel1p19q was not found in the final cohort workbook.');
end

y = normalizeOutcome(F.Codel1p19q);
grade3 = double(F.TumorGrade==3);
logVolume = log(double(F.WTVolumeML));
subjectID = F.SubjectID;
n = height(F);

if nnz(y)~=61 || nnz(~y)~=63
    warning('Expected 61/63 outcome split but found %d/%d.',nnz(y),nnz(~y));
end
if any(~isfinite(logVolume))
    error('Whole-tumor volume must be positive and finite.');
end

%% Build 456-column histogram candidate matrix
H = readtable(histogramWorkbook,'Sheet','02_HistogramFeatures');
H.SubjectID = upperCellText(H.SubjectID);
featureNames = {'Mean','SD','CV','Minimum','P05','P10','P25','Median', ...
    'P75','P90','P95','Maximum','IQR','Range90','Skewness', ...
    'KurtosisExcess','MedianAbsoluteDeviation','Energy','Entropy'};
for i=1:numel(featureNames)
    if ~ismember(featureNames{i},H.Properties.VariableNames)
        error('Histogram feature column missing: %s',featureNames{i});
    end
end

regions = uniqueStableText(H.Region);
modalities = uniqueStableText(H.Modality);
expectedCandidates = numel(regions)*numel(modalities)*numel(featureNames);
if expectedCandidates~=456
    warning('Expected 456 candidates but matrix design implies %d.', ...
        expectedCandidates);
end

Xhist = nan(n,expectedCandidates);
histLabels = cell(expectedCandidates,1);
histRegion = cell(expectedCandidates,1);
histModality = cell(expectedCandidates,1);
histFeature = cell(expectedCandidates,1);
c = 0;
for r=1:numel(regions)
    for m=1:numel(modalities)
        rows = strcmpi(toCellText(H.Region),regions{r}) & ...
            strcmpi(toCellText(H.Modality),modalities{m});
        block = H(rows,:);
        [found,order] = ismember(subjectID,block.SubjectID);
        if ~all(found)
            error('Missing histogram rows for %s / %s.', ...
                regions{r},modalities{m});
        end
        block = block(order,:);
        for f=1:numel(featureNames)
            c=c+1;
            Xhist(:,c)=double(block.(featureNames{f}));
            histRegion{c}=regions{r};
            histModality{c}=modalities{m};
            histFeature{c}=featureNames{f};
            histLabels{c}=sprintf('%s__%s__%s', ...
                regions{r},modalities{m},featureNames{f});
        end
    end
end

%% Build upper-tail spatial candidate matrix
T = readtable(tailWorkbook,'Sheet','02_SubjectFeatures');
T.SubjectID = upperCellText(T.SubjectID);
[found,order] = ismember(subjectID,T.SubjectID);
if ~all(found),error('Tail workbook is missing final-cohort subjects.');end
T = T(order,:);

anchorName = 'Core3mmT1CEP90';
if ~ismember(anchorName,T.Properties.VariableNames)
    error('%s was not found in the tail workbook.',anchorName);
end
anchorP90 = double(T.(anchorName));

% Exclude non-spatial descriptors and definition-constrained checks.
excludeSpatial = { ...
    'SubjectID','Outcome','Grade','WTVolumeML','LogWTVolume', ...
    'Core3mmVoxelCount','Core3mmVolumeML','Core3mmT1CEP90', ...
    'Core3mmT1CEP95','P90FractionCore3mm','P95FractionCore3mm', ...
    'P90Core2OverlapFraction','P95Core2OverlapFraction', ...
    'P95WithinP90Fraction','P90MapPath','P95MapPath'};

candidateMask = false(1,width(T));
for j=1:width(T)
    name=T.Properties.VariableNames{j};
    if ismember(name,excludeSpatial),continue;end
    value=T.(name);
    if isnumeric(value) || islogical(value)
        candidateMask(j)=true;
    end
end
spatialNames = T.Properties.VariableNames(candidateMask);
Xspatial = nan(n,numel(spatialNames));
for j=1:numel(spatialNames)
    Xspatial(:,j)=double(T.(spatialNames{j}));
end

% Remove constant or nearly constant candidates globally only as a pure
% implementation check. No outcome information is used here.
keep = false(1,size(Xspatial,2));
for j=1:size(Xspatial,2)
    x=Xspatial(:,j);
    keep(j)=all(isfinite(x)) && std(x)>1e-12 && numel(unique(x))>2;
end
Xspatial=Xspatial(:,keep);
spatialNames=spatialNames(keep);

fprintf('Histogram candidates: %d\n',size(Xhist,2));
fprintf('Eligible spatial candidates: %d\n',size(Xspatial,2));

%% Preallocate outer predictions and selection records
nOuter = cfg.OuterFolds*cfg.OuterRepeats;
outerPredictionHist = nan(n,cfg.OuterRepeats);
outerPredictionAnchor = nan(n,cfg.OuterRepeats);
outerPredictionNestedSpatial = nan(n,cfg.OuterRepeats);
outerPredictionOriginalFixed = nan(n,cfg.OuterRepeats);

foldRows = cell(nOuter,18);
outerCounter=0;
histSelectionCount=zeros(size(Xhist,2),1);
spatialSelectionCount=zeros(size(Xspatial,2),1);

% Original fixed spatial feature for transparent comparison.
originalSpatialName='P90DeepCoreFraction';
originalSpatialIndex=find(strcmp(spatialNames,originalSpatialName),1);
if isempty(originalSpatialIndex)
    error('%s was not found among eligible spatial features.', ...
        originalSpatialName);
end

%% Outer repeated stratified CV
for rep=1:cfg.OuterRepeats
    outerFold = makeStratifiedFolds(y,cfg.OuterFolds, ...
        cfg.RandomSeed+10000*rep);

    for fold=1:cfg.OuterFolds
        outerCounter=outerCounter+1;
        test = outerFold==fold;
        train = ~test;

        % -------- Analysis A: nested selection among all 456 candidates
        % Every candidate uses identical inner-fold assignments within this
        % outer fold; only the feature values differ.
        histScores = nan(size(Xhist,2),1);
        if parallelUsed
            parfor j=1:size(Xhist,2)
                x=Xhist(:,j);
                if all(isfinite(x(train))) && std(x(train))>1e-12
                    histScores(j)=innerCVAUC(y(train),grade3(train), ...
                        logVolume(train),x(train),cfg, ...
                        cfg.RandomSeed+rep*100000+fold*1000);
                end
            end
        else
            for j=1:size(Xhist,2)
                x=Xhist(:,j);
                if all(isfinite(x(train))) && std(x(train))>1e-12
                    histScores(j)=innerCVAUC(y(train),grade3(train), ...
                        logVolume(train),x(train),cfg, ...
                        cfg.RandomSeed+rep*100000+fold*1000);
                end
            end
        end
        selectedHist=selectBestCandidate(histScores,histLabels);
        histSelectionCount(selectedHist)=histSelectionCount(selectedHist)+1;

        pHist=fitPredictOuter(y(train),grade3(train),logVolume(train), ...
            Xhist(train,selectedHist),grade3(test),logVolume(test), ...
            Xhist(test,selectedHist),cfg);
        outerPredictionHist(test,rep)=pHist;

        % -------- Fixed anchor-only model
        pAnchor=fitPredictOuter(y(train),grade3(train),logVolume(train), ...
            anchorP90(train),grade3(test),logVolume(test), ...
            anchorP90(test),cfg);
        outerPredictionAnchor(test,rep)=pAnchor;

        % -------- Analysis B: nested spatial selection conditional on P90
        % Every spatial candidate uses identical inner-fold assignments
        % within this outer fold.
        spatialScores=nan(size(Xspatial,2),1);
        if parallelUsed
            parfor j=1:size(Xspatial,2)
                x=Xspatial(:,j);
                if all(isfinite(x(train))) && std(x(train))>1e-12
                    spatialScores(j)=innerCVAUC2(y(train),grade3(train), ...
                        logVolume(train),anchorP90(train),x(train),cfg, ...
                        cfg.RandomSeed+rep*200000+fold*2000);
                end
            end
        else
            for j=1:size(Xspatial,2)
                x=Xspatial(:,j);
                if all(isfinite(x(train))) && std(x(train))>1e-12
                    spatialScores(j)=innerCVAUC2(y(train),grade3(train), ...
                        logVolume(train),anchorP90(train),x(train),cfg, ...
                        cfg.RandomSeed+rep*200000+fold*2000);
                end
            end
        end
        selectedSpatial=selectBestCandidate(spatialScores,spatialNames);
        spatialSelectionCount(selectedSpatial)= ...
            spatialSelectionCount(selectedSpatial)+1;

        pNestedSpatial=fitPredictOuter2(y(train),grade3(train), ...
            logVolume(train),anchorP90(train), ...
            Xspatial(train,selectedSpatial),grade3(test), ...
            logVolume(test),anchorP90(test), ...
            Xspatial(test,selectedSpatial),cfg);
        outerPredictionNestedSpatial(test,rep)=pNestedSpatial;

        % -------- Original fixed two-feature phenotype model
        pOriginal=fitPredictOuter2(y(train),grade3(train), ...
            logVolume(train),anchorP90(train), ...
            Xspatial(train,originalSpatialIndex),grade3(test), ...
            logVolume(test),anchorP90(test), ...
            Xspatial(test,originalSpatialIndex),cfg);
        outerPredictionOriginalFixed(test,rep)=pOriginal;

        % Fold-level records
        outerAUC_Hist=aucLocal(y(test),pHist);
        outerAUC_Anchor=aucLocal(y(test),pAnchor);
        outerAUC_NestedSpatial=aucLocal(y(test),pNestedSpatial);
        outerAUC_Original=aucLocal(y(test),pOriginal);
        foldRows(outerCounter,:)={rep,fold,nnz(train),nnz(test), ...
            histLabels{selectedHist},histScores(selectedHist), ...
            spatialNames{selectedSpatial},spatialScores(selectedSpatial), ...
            outerAUC_Hist,outerAUC_Anchor,outerAUC_NestedSpatial, ...
            outerAUC_Original,brierLocal(y(test),pHist), ...
            brierLocal(y(test),pAnchor), ...
            brierLocal(y(test),pNestedSpatial), ...
            brierLocal(y(test),pOriginal),nnz(y(test)),nnz(~y(test))};
    end
    fprintf('Completed outer repeat %d/%d\n',rep,cfg.OuterRepeats);
end

if any(isnan(outerPredictionHist(:))) || ...
        any(isnan(outerPredictionAnchor(:))) || ...
        any(isnan(outerPredictionNestedSpatial(:))) || ...
        any(isnan(outerPredictionOriginalFixed(:)))
    error('At least one outer prediction is missing.');
end

%% Subject-level mean OOF predictions
meanHist=mean(outerPredictionHist,2);
meanAnchor=mean(outerPredictionAnchor,2);
meanNestedSpatial=mean(outerPredictionNestedSpatial,2);
meanOriginalFixed=mean(outerPredictionOriginalFixed,2);

subjectPredictions=table(subjectID,y,grade3,logVolume, ...
    meanHist,meanAnchor,meanNestedSpatial,meanOriginalFixed, ...
    'VariableNames',{'SubjectID','Outcome','Grade3','LogWTVolume', ...
    'NestedHistogram_MeanOOFProbability', ...
    'FixedAnchor_MeanOOFProbability', ...
    'NestedSpatialConditional_MeanOOFProbability', ...
    'OriginalFixedTwoFeature_MeanOOFProbability'});

%% Performance and bootstrap confidence intervals
modelNames={'NestedHistogramSelection';'FixedP90Anchor'; ...
    'NestedSpatialSelectionConditionalOnP90'; ...
    'OriginalFixedP90PlusDeepCore'};
predictions=[meanHist,meanAnchor,meanNestedSpatial,meanOriginalFixed];
performanceRows=cell(numel(modelNames),10);
for j=1:numel(modelNames)
    p=predictions(:,j);
    [aucCI,brierCI]=bootstrapPerformance(y,p,cfg.BootstrapReplicates, ...
        cfg.RandomSeed+500000+j);
    [calInt,calSlope]=calibrationLocal(y,p,cfg);
    performanceRows(j,:)={modelNames{j},aucLocal(y,p), ...
        aucCI(1),aucCI(2),brierLocal(y,p),brierCI(1),brierCI(2), ...
        calInt,calSlope,n};
end
performance=cell2table(performanceRows,'VariableNames', ...
    {'Model','SubjectMeanOOFAUC','AUC_CI_Lower','AUC_CI_Upper', ...
    'BrierScore','Brier_CI_Lower','Brier_CI_Upper', ...
    'CalibrationIntercept','CalibrationSlope','N'});

%% Paired bootstrap comparisons
comparisonPairs={ ...
    'FixedP90Anchor','NestedSpatialSelectionConditionalOnP90',2,3; ...
    'FixedP90Anchor','OriginalFixedP90PlusDeepCore',2,4; ...
    'NestedSpatialSelectionConditionalOnP90', ...
        'OriginalFixedP90PlusDeepCore',3,4};
pairedRows=cell(size(comparisonPairs,1),10);
for k=1:size(comparisonPairs,1)
    a=comparisonPairs{k,3};b=comparisonPairs{k,4};
    res=pairedBootstrap(y,predictions(:,a),predictions(:,b), ...
        cfg.BootstrapReplicates,cfg.RandomSeed+600000+k);
    pairedRows(k,:)={comparisonPairs{k,1},comparisonPairs{k,2}, ...
        res.DeltaAUC,res.DeltaAUC_CI(1),res.DeltaAUC_CI(2), ...
        res.ProbabilityAUCPositive,res.DeltaBrier, ...
        res.DeltaBrier_CI(1),res.DeltaBrier_CI(2), ...
        res.ProbabilityBrierNegative};
end
paired=cell2table(pairedRows,'VariableNames', ...
    {'ReferenceModel','ComparisonModel','DeltaAUC', ...
    'DeltaAUC_CI_Lower','DeltaAUC_CI_Upper', ...
    'ProbabilityDeltaAUCPositive','DeltaBrier', ...
    'DeltaBrier_CI_Lower','DeltaBrier_CI_Upper', ...
    'ProbabilityDeltaBrierNegative'});

%% Selection frequencies
histSelection=table(histLabels,histRegion,histModality,histFeature, ...
    histSelectionCount,100*histSelectionCount/nOuter, ...
    'VariableNames',{'Candidate','Region','Modality','Feature', ...
    'SelectionCount','SelectionPercent'});
histSelection=sortrows(histSelection, ...
    {'SelectionCount','Candidate'},{'descend','ascend'});

spatialLabels=spatialNames(:);
spatialSelection=table(spatialLabels,spatialSelectionCount, ...
    100*spatialSelectionCount/nOuter, ...
    'VariableNames',{'SpatialFeature','SelectionCount','SelectionPercent'});
spatialSelection=sortrows(spatialSelection, ...
    {'SelectionCount','SpatialFeature'},{'descend','ascend'});

outerFoldResults=cell2table(foldRows,'VariableNames', ...
    {'OuterRepeat','OuterFold','NTrain','NTest', ...
    'SelectedHistogramCandidate','InnerAUC_Histogram', ...
    'SelectedSpatialFeature','InnerAUC_Spatial', ...
    'OuterAUC_NestedHistogram','OuterAUC_FixedAnchor', ...
    'OuterAUC_NestedSpatialConditional','OuterAUC_OriginalFixed', ...
    'OuterBrier_NestedHistogram','OuterBrier_FixedAnchor', ...
    'OuterBrier_NestedSpatialConditional','OuterBrier_OriginalFixed', ...
    'NCodeletedTest','NNonCodeletedTest'});

%% Configuration output
configItem={ ...
    'RandomSeed';'OuterFolds';'OuterRepeats';'InnerFolds'; ...
    'InnerRepeats';'HistogramCandidateCount'; ...
    'SpatialCandidateCount';'BootstrapReplicates'; ...
    'NestedHistogramInterpretation';'NestedSpatialInterpretation';'ParallelUsed'};
configValue={ ...
    num2str(cfg.RandomSeed);num2str(cfg.OuterFolds); ...
    num2str(cfg.OuterRepeats);num2str(cfg.InnerFolds); ...
    num2str(cfg.InnerRepeats);num2str(size(Xhist,2)); ...
    num2str(size(Xspatial,2));num2str(cfg.BootstrapReplicates); ...
    'Full nested selection among all histogram candidates'; ...
    ['Nested spatial selection conditional on fixed Core3mm T1CE P90 ' ...
     'anchor; not a full recreation of both discovery stages']; ...
    mat2str(parallelUsed)};
configTable=table(configItem,configValue, ...
    'VariableNames',{'Item','Value'});

%% Write workbook
if exist(outputWorkbook,'file')
    try,delete(outputWorkbook);catch
        error('Close the output workbook before rerunning.');
    end
end
writetable(configTable,outputWorkbook,'Sheet','00_Config');
writetable(subjectPredictions,outputWorkbook,'Sheet','01_SubjectPredictions');
writetable(performance,outputWorkbook,'Sheet','02_Performance');
writetable(histSelection,outputWorkbook,'Sheet','03_HistSelectionFrequency');
writetable(spatialSelection,outputWorkbook,'Sheet','04_SpatialSelectionFrequency');
writetable(outerFoldResults,outputWorkbook,'Sheet','05_OuterFoldResults');
writetable(paired,outputWorkbook,'Sheet','06_PairedBootstrap');

results=struct('OutputWorkbook',outputWorkbook, ...
    'Performance',performance,'PairedComparisons',paired, ...
    'HistogramSelectionFrequency',histSelection, ...
    'SpatialSelectionFrequency',spatialSelection, ...
    'SubjectPredictions',subjectPredictions);

fprintf('\nNested cross-validation completed.\nOutput: %s\n',outputWorkbook);
disp(performance);
disp(paired);
end

%% Inner CV: one histogram feature
function score=innerCVAUC(y,grade3,logVolume,x,cfg,seed)
allPred=[];allY=[];
for rep=1:cfg.InnerRepeats
    folds=makeStratifiedFolds(y,cfg.InnerFolds,seed+rep);
    pred=nan(numel(y),1);
    for fold=1:cfg.InnerFolds
        test=folds==fold;train=~test;
        pred(test)=fitPredictOuter(y(train),grade3(train), ...
            logVolume(train),x(train),grade3(test), ...
            logVolume(test),x(test),cfg);
    end
    allPred=[allPred;pred]; %#ok<AGROW>
    allY=[allY;y]; %#ok<AGROW>
end
score=aucLocal(allY,allPred);
end

%% Inner CV: anchor plus one spatial feature
function score=innerCVAUC2(y,grade3,logVolume,anchor,x,cfg,seed)
allPred=[];allY=[];
for rep=1:cfg.InnerRepeats
    folds=makeStratifiedFolds(y,cfg.InnerFolds,seed+rep);
    pred=nan(numel(y),1);
    for fold=1:cfg.InnerFolds
        test=folds==fold;train=~test;
        pred(test)=fitPredictOuter2(y(train),grade3(train), ...
            logVolume(train),anchor(train),x(train),grade3(test), ...
            logVolume(test),anchor(test),x(test),cfg);
    end
    allPred=[allPred;pred]; %#ok<AGROW>
    allY=[allY;y]; %#ok<AGROW>
end
score=aucLocal(allY,allPred);
end

%% Model fit/predict helpers
function p=fitPredictOuter(yTrain,gradeTrain,volumeTrain,xTrain, ...
    gradeTest,volumeTest,xTest,cfg)
[xTrainZ,xTestZ]=standardizeTrainTest(xTrain,xTest);
XTrain=[ones(numel(yTrain),1),gradeTrain,volumeTrain,xTrainZ];
XTest=[ones(numel(gradeTest),1),gradeTest,volumeTest,xTestZ];
beta=fitLogisticIRLS(XTrain,yTrain,cfg);
p=sigmoid(XTest*beta);
end

function p=fitPredictOuter2(yTrain,gradeTrain,volumeTrain,anchorTrain, ...
    xTrain,gradeTest,volumeTest,anchorTest,xTest,cfg)
[anchorTrainZ,anchorTestZ]=standardizeTrainTest(anchorTrain,anchorTest);
[xTrainZ,xTestZ]=standardizeTrainTest(xTrain,xTest);
XTrain=[ones(numel(yTrain),1),gradeTrain,volumeTrain, ...
    anchorTrainZ,xTrainZ];
XTest=[ones(numel(gradeTest),1),gradeTest,volumeTest, ...
    anchorTestZ,xTestZ];
beta=fitLogisticIRLS(XTrain,yTrain,cfg);
p=sigmoid(XTest*beta);
end

function [trainZ,testZ]=standardizeTrainTest(trainX,testX)
mu=mean(trainX);sigma=std(trainX);
if ~isfinite(sigma)||sigma<=1e-12,sigma=1;end
trainZ=(trainX-mu)/sigma;testZ=(testX-mu)/sigma;
end

function beta=fitLogisticIRLS(X,y,cfg)
y=double(y(:));beta=zeros(size(X,2),1);
for iter=1:cfg.MaxIRLSIterations
    eta=X*beta;p=sigmoid(eta);w=max(p.*(1-p),1e-8);
    z=eta+(y-p)./w;
    XWX=X'*(X.*w)+cfg.RidgeEpsilon*eye(size(X,2));
    XWz=X'*(w.*z);
    betaNew=XWX\XWz;
    if max(abs(betaNew-beta))<cfg.IRLSTolerance,beta=betaNew;return;end
    beta=betaNew;
end
end

function p=sigmoid(z)
z=max(min(z,35),-35);p=1./(1+exp(-z));
end

%% Selection
function index=selectBestCandidate(scores,labels)
valid=find(isfinite(scores));
if isempty(valid),error('No eligible candidate in an outer fold.');end
best=max(scores(valid));
tied=valid(abs(scores(valid)-best)<1e-12);
if numel(tied)==1,index=tied;return;end
names=labels(tied);[~,order]=sort(lower(names));index=tied(order(1));
end

%% Stratified folds
function folds=makeStratifiedFolds(y,k,seed)
rng(seed,'twister');folds=zeros(numel(y),1);
for value=[false true]
    idx=find(y==value);idx=idx(randperm(numel(idx)));
    assignment=mod((0:numel(idx)-1)',k)+1;
    folds(idx)=assignment;
end
end

%% Metrics
function auc=aucLocal(y,score)
y=logical(y(:));score=double(score(:));
valid=isfinite(score);y=y(valid);score=score(valid);
positive=score(y);negative=score(~y);
if isempty(positive)||isempty(negative),auc=NaN;return;end
allScores=[positive;negative];ranks=averageRanks(allScores);
nPos=numel(positive);nNeg=numel(negative);
auc=(sum(ranks(1:nPos))-nPos*(nPos+1)/2)/(nPos*nNeg);
end

function ranks=averageRanks(x)
[sorted,order]=sort(x);ranks=zeros(size(x));i=1;
while i<=numel(x)
    j=i;while j<numel(x)&&sorted(j+1)==sorted(i),j=j+1;end
    ranks(order(i:j))=(i+j)/2;i=j+1;
end
end

function value=brierLocal(y,p)
value=mean((double(y)-double(p)).^2);
end

function [intercept,slope]=calibrationLocal(y,p,cfg)
p=min(max(p,1e-6),1-1e-6);logit=log(p./(1-p));
X=[ones(numel(y),1),logit];beta=fitLogisticIRLS(X,y,cfg);
intercept=beta(1);slope=beta(2);
end

%% Bootstrap
function [aucCI,brierCI]=bootstrapPerformance(y,p,B,seed)
rng(seed,'twister');aucValues=nan(B,1);brierValues=nan(B,1);
pos=find(y);neg=find(~y);
for b=1:B
    idx=[pos(randi(numel(pos),numel(pos),1)); ...
         neg(randi(numel(neg),numel(neg),1))];
    aucValues(b)=aucLocal(y(idx),p(idx));
    brierValues(b)=brierLocal(y(idx),p(idx));
end
aucCI=[percentileLocal(aucValues,2.5),percentileLocal(aucValues,97.5)];
brierCI=[percentileLocal(brierValues,2.5), ...
    percentileLocal(brierValues,97.5)];
end

function res=pairedBootstrap(y,pRef,pComp,B,seed)
rng(seed,'twister');dA=nan(B,1);dB=nan(B,1);pos=find(y);neg=find(~y);
for b=1:B
    idx=[pos(randi(numel(pos),numel(pos),1)); ...
         neg(randi(numel(neg),numel(neg),1))];
    dA(b)=aucLocal(y(idx),pComp(idx))-aucLocal(y(idx),pRef(idx));
    dB(b)=brierLocal(y(idx),pComp(idx))-brierLocal(y(idx),pRef(idx));
end
res.DeltaAUC=aucLocal(y,pComp)-aucLocal(y,pRef);
res.DeltaAUC_CI=[percentileLocal(dA,2.5),percentileLocal(dA,97.5)];
res.ProbabilityAUCPositive=mean(dA>0);
res.DeltaBrier=brierLocal(y,pComp)-brierLocal(y,pRef);
res.DeltaBrier_CI=[percentileLocal(dB,2.5), ...
    percentileLocal(dB,97.5)];
res.ProbabilityBrierNegative=mean(dB<0);
end

%% Utilities
function sheet=chooseSheet(path,candidates)
[~,sheets]=xlsfinfo(path);
for i=1:numel(candidates)
    if any(strcmp(sheets,candidates{i})),sheet=candidates{i};return;end
end
error('Required sheet was not found in %s.',path);
end

function outcome=normalizeOutcome(values)
if islogical(values),outcome=values(:);return;end
if isnumeric(values),outcome=double(values(:))==1;return;end
text=lowerCellText(values);
outcome=strcmp(text,'co-deleted')|strcmp(text,'codeleted')| ...
    strcmp(text,'true')|strcmp(text,'1');
end

function text=toCellText(values)
if iscell(values)
    text=cell(size(values));
    for i=1:numel(values)
        v=values{i};
        if ischar(v),text{i}=v;
        elseif isstring(v),text{i}=char(v);
        elseif isnumeric(v)&&isscalar(v)&&isfinite(v),text{i}=num2str(v);
        else,text{i}='';end
    end
elseif isstring(values)||iscategorical(values),text=cellstr(values);
elseif ischar(values),text=cellstr(values);
elseif isnumeric(values),text=arrayfun(@num2str,values,'UniformOutput',false);
else,text=cellstr(string(values));end
text=text(:);
end

function text=upperCellText(values)
text=toCellText(values);
for i=1:numel(text),text{i}=upper(strtrim(text{i}));end
end

function text=lowerCellText(values)
text=toCellText(values);
for i=1:numel(text),text{i}=lower(strtrim(text{i}));end
end

function values=uniqueStableText(column)
text=toCellText(column);values=unique(text,'stable');
end

function q=percentileLocal(x,p)
x=sort(x(isfinite(x)));
position=1+(numel(x)-1)*p/100;
lo=floor(position);hi=ceil(position);
if lo==hi,q=x(lo);else,q=x(lo)+(position-lo)*(x(hi)-x(lo));end
end
