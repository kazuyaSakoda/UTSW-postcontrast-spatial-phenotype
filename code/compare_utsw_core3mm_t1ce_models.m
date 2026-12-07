function [modelResults, pairwiseResults, coefficientResults] = ...
    compare_utsw_core3mm_t1ce_models(finalCohortWorkbook, ...
    tailWorkbook, outputRoot)
% COMPARE_UTSW_CORE3MM_T1CE_MODELS
% MATLAB R2019a compatible. No Statistics Toolbox required.
%
% Purpose
%   Compare a small set fixed after exploratory feature analyses of Core3mm T1CE models using exactly
%   the same repeated stratified folds. This script evaluates whether the
%   spatial distribution of the P90 T1CE tail adds predictive information
%   beyond Core3mm T1CE P90 intensity alone.
%
% Fixed models
%   Model 0: Grade3 + log(WT volume)
%   Model 1: Model 0 + Core3mm T1CE P90
%   Model 2: Model 0 + P90 deep-core fraction
%   Model 3: Model 0 + Core3mm T1CE P90 + P90 deep-core fraction
%   Model 4: Model 0 + Core3mm T1CE P90 + P90 deep-core fraction
%                    + P90 mean distance to Core3mm centroid
%
% Internal validation
%   Repeated stratified 5-fold cross-validation, 20 repeats.
%   All models use the same folds.
%   Standardization is learned in each training fold only.
%   Youden threshold is selected in each training fold only.
%
% Primary performance estimate
%   Each subject has one out-of-fold prediction per repeat. The 20 OOF
%   probabilities are averaged per subject. Subject-mean OOF AUC, Brier
%   score, calibration intercept/slope, sensitivity, and specificity are
%   reported. Repeated predictions are not treated as independent cases.
%
% Uncertainty and model comparison
%   - Subject-level stratified bootstrap 95% CIs.
%   - Paired subject-level bootstrap for delta AUC and delta Brier score.
%   - Per-repeat paired AUC differences are also reported descriptively.
%
% Coefficient stability
%   Standardized coefficients from all 100 training folds are summarized
%   by median, IQR, sign-consistency, and selection-free convergence.
%
% Additional diagnostics
%   - Spearman correlation among the three candidate imaging features.
%   - VIF for Model 4 imaging predictors.
%
% Default inputs
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx
%
% Output
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CEModelComparison.xlsx
%   PATH_TO_OUTPUT_DIRECTORY\Core3mmT1CEModelFigures\
%
% Run
%   compare_utsw_core3mm_t1ce_models

%% Settings
if nargin < 1 || isempty(finalCohortWorkbook)
    finalCohortWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx';
end
if nargin < 2 || isempty(tailWorkbook)
    tailWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx';
end
if nargin < 3 || isempty(outputRoot)
    outputRoot = 'PATH_TO_OUTPUT_DIRECTORY';
end
finalCohortWorkbook = char(finalCohortWorkbook);
tailWorkbook = char(tailWorkbook);
outputRoot = char(outputRoot);
outputWorkbook = fullfile(outputRoot, ...
    'UTSW_Core3mmT1CEModelComparison.xlsx');
figureRoot = fullfile(outputRoot,'Core3mmT1CEModelFigures');
versionText = '1.0.0';
runTime = datestr(now,31);

nFolds = 5;
nRepeats = 20;
bootstrapIterations = 5000;
randomSeed = 20261030;
rng(randomSeed,'twister');

if ~exist(finalCohortWorkbook,'file')
    error('Final cohort workbook was not found:\n%s',finalCohortWorkbook);
end
if ~exist(tailWorkbook,'file')
    error('Core3mm T1CE tail workbook was not found:\n%s',tailWorkbook);
end
if ~exist(outputRoot,'dir'), mkdir(outputRoot); end
if ~exist(figureRoot,'dir'), mkdir(figureRoot); end

fprintf('============================================================\n');
fprintf('UTSW Core3mm T1CE fixed-model comparison v%s\n',versionText);
fprintf('CV: %d folds x %d repeats\n',nFolds,nRepeats);
fprintf('Bootstrap: %d subject-level replicates\n',bootstrapIterations);
fprintf('============================================================\n\n');

%% Read and align cohort data
M = readtable(finalCohortWorkbook,'Sheet','02_FinalManifest');
requiredM = {'SubjectID','FinalAnalysisReady','TumorGrade', ...
    'Codel1p19q','WTVolumeML'};
assertVariables(M,requiredM,'02_FinalManifest');
M = M(logical(M.FinalAnalysisReady),:);
SubjectID = upperCellText(M.SubjectID);
TumorGrade = double(M.TumorGrade);
Codel1p19q = lowerCellText(M.Codel1p19q);
Outcome = strcmp(Codel1p19q,'co-deleted');
WTVolumeML = double(M.WTVolumeML);

T = readtable(tailWorkbook,'Sheet','02_SubjectFeatures');
requiredT = {'SubjectID','Status','Core3mmT1CEP90', ...
    'P90DeepCoreFraction','P90MeanDistanceToCoreCentroidMM'};
assertVariables(T,requiredT,'02_SubjectFeatures');
idsT = upperCellText(T.SubjectID);
[found,row] = ismember(SubjectID,idsT);
if ~all(found)
    error('Subjects missing from 02_SubjectFeatures: %s', ...
        strjoin(SubjectID(~found),' | '));
end
T = T(row,:);
if any(~strcmp(toCellText(T.Status),'SUCCESS'))
    error('One or more tail-feature subjects did not have SUCCESS status.');
end

Core3mmT1CEP90 = double(T.Core3mmT1CEP90);
P90DeepCoreFraction = double(T.P90DeepCoreFraction);
P90MeanDistanceToCoreCentroidMM = ...
    double(T.P90MeanDistanceToCoreCentroidMM);

allValues = [TumorGrade,WTVolumeML,Core3mmT1CEP90, ...
    P90DeepCoreFraction,P90MeanDistanceToCoreCentroidMM];
if any(~isfinite(allValues(:)))
    error('Nonfinite value was found in the fixed-model inputs.');
end
n = numel(Outcome);

%% Fixed models for final comparison
modelNames = { ...
    'Model0_Baseline'; ...
    'Model1_T1CE_P90'; ...
    'Model2_DeepCoreFraction'; ...
    'Model3_P90_Plus_DeepCore'; ...
    'Model4_P90_DeepCore_CentroidDistance'};
modelDescriptions = { ...
    'Grade3 + log(WT volume)'; ...
    'Baseline + Core3mm T1CE P90'; ...
    'Baseline + P90 deep-core fraction'; ...
    'Baseline + Core3mm T1CE P90 + P90 deep-core fraction'; ...
    ['Baseline + Core3mm T1CE P90 + P90 deep-core fraction + ' ...
     'P90 mean distance to Core3mm centroid']};
modelFeatures = { ...
    {}; ...
    {'Core3mmT1CEP90'}; ...
    {'P90DeepCoreFraction'}; ...
    {'Core3mmT1CEP90','P90DeepCoreFraction'}; ...
    {'Core3mmT1CEP90','P90DeepCoreFraction', ...
     'P90MeanDistanceToCoreCentroidMM'}};

featureData = struct();
featureData.Core3mmT1CEP90 = Core3mmT1CEP90;
featureData.P90DeepCoreFraction = P90DeepCoreFraction;
featureData.P90MeanDistanceToCoreCentroidMM = ...
    P90MeanDistanceToCoreCentroidMM;

%% One common repeated stratified fold set
foldAssignments = makeRepeatedStratifiedFolds( ...
    Outcome,nFolds,nRepeats);

nModels = numel(modelNames);
subjectPredictionMatrix = nan(n,nRepeats,nModels);
subjectClassMatrix = false(n,nRepeats,nModels);
repeatAUCMatrix = nan(nRepeats,nModels);
repeatBrierMatrix = nan(nRepeats,nModels);

CoefModel = {};
CoefRepeat = [];
CoefFold = [];
CoefName = {};
CoefValue = [];
Converged = [];

for model = 1:nModels
    fprintf('Model %d/%d: %s\n',model,nModels,modelNames{model});
    X = [double(TumorGrade==3),log(max(WTVolumeML,eps))];
    predictorNames = {'Grade3','LogWTVolume'};
    for f = 1:numel(modelFeatures{model})
        name = modelFeatures{model}{f};
        X = [X,featureData.(name)]; %#ok<AGROW>
        predictorNames{end+1} = name; %#ok<AGROW>
    end

    for rep = 1:nRepeats
        for fold = 1:nFolds
            test = foldAssignments(:,rep)==fold;
            train = ~test;
            [Xtrain,Xtest] = standardizeTrainTest( ...
                X(train,:),X(test,:),3);
            [beta,~,ok] = logisticIRLSLocal( ...
                Xtrain,double(Outcome(train)));
            if ~ok
                error('Model did not converge: %s, repeat %d, fold %d.', ...
                    modelNames{model},rep,fold);
            end
            pTrain = logisticPredictLocal(Xtrain,beta);
            pTest = logisticPredictLocal(Xtest,beta);
            threshold = youdenThresholdLocal(Outcome(train),pTrain);
            subjectPredictionMatrix(test,rep,model) = pTest;
            subjectClassMatrix(test,rep,model) = pTest>=threshold;

            namesWithIntercept = [{'Intercept'},predictorNames];
            for b = 1:numel(beta)
                CoefModel{end+1,1} = modelNames{model}; %#ok<AGROW>
                CoefRepeat(end+1,1) = rep; %#ok<AGROW>
                CoefFold(end+1,1) = fold; %#ok<AGROW>
                CoefName{end+1,1} = namesWithIntercept{b}; %#ok<AGROW>
                CoefValue(end+1,1) = beta(b); %#ok<AGROW>
                Converged(end+1,1) = ok; %#ok<AGROW>
            end
        end
        repProb = subjectPredictionMatrix(:,rep,model);
        [~,~,~,repeatAUCMatrix(rep,model)] = ...
            rocLocal(Outcome,repProb);
        repeatBrierMatrix(rep,model) = ...
            mean((repProb-double(Outcome)).^2);
    end
end

%% Subject-mean predictions and performance
SubjectMeanPrediction = nan(n,nModels);
SubjectMajorityClass = false(n,nModels);
for model = 1:nModels
    SubjectMeanPrediction(:,model) = ...
        mean(subjectPredictionMatrix(:,:,model),2);
    SubjectMajorityClass(:,model) = ...
        mean(subjectClassMatrix(:,:,model),2)>=0.5;
end

ModelName = modelNames;
Description = modelDescriptions;
SubjectMeanOOFAUC = nan(nModels,1);
AUC_CI_Lower = nan(nModels,1);
AUC_CI_Upper = nan(nModels,1);
MeanRepeatAUC = nan(nModels,1);
SDRepeatAUC = nan(nModels,1);
SubjectMeanBrier = nan(nModels,1);
Brier_CI_Lower = nan(nModels,1);
Brier_CI_Upper = nan(nModels,1);
Sensitivity = nan(nModels,1);
Specificity = nan(nModels,1);
CalibrationIntercept = nan(nModels,1);
CalibrationSlope = nan(nModels,1);

for model = 1:nModels
    prob = SubjectMeanPrediction(:,model);
    classValue = SubjectMajorityClass(:,model);
    [~,~,~,SubjectMeanOOFAUC(model)] = rocLocal(Outcome,prob);
    [aucBoot,brierBoot] = bootstrapPerformanceLocal( ...
        Outcome,prob,bootstrapIterations);
    AUC_CI_Lower(model) = percentileLocal(aucBoot,2.5);
    AUC_CI_Upper(model) = percentileLocal(aucBoot,97.5);
    SubjectMeanBrier(model) = mean((prob-double(Outcome)).^2);
    Brier_CI_Lower(model) = percentileLocal(brierBoot,2.5);
    Brier_CI_Upper(model) = percentileLocal(brierBoot,97.5);
    MeanRepeatAUC(model) = mean(repeatAUCMatrix(:,model));
    SDRepeatAUC(model) = std(repeatAUCMatrix(:,model),0);
    Sensitivity(model) = sum(classValue&Outcome)/nnz(Outcome);
    Specificity(model) = sum(~classValue&~Outcome)/nnz(~Outcome);
    [CalibrationIntercept(model),CalibrationSlope(model)] = ...
        calibrationLocal(Outcome,prob);
end

DeltaAUCvsBaseline = SubjectMeanOOFAUC-SubjectMeanOOFAUC(1);
DeltaBriervsBaseline = SubjectMeanBrier-SubjectMeanBrier(1);
modelResults = table(ModelName,Description,SubjectMeanOOFAUC, ...
    AUC_CI_Lower,AUC_CI_Upper,MeanRepeatAUC,SDRepeatAUC, ...
    SubjectMeanBrier,Brier_CI_Lower,Brier_CI_Upper,Sensitivity, ...
    Specificity,CalibrationIntercept,CalibrationSlope, ...
    DeltaAUCvsBaseline,DeltaBriervsBaseline);
modelResults = sortrows(modelResults,'SubjectMeanOOFAUC','descend');

%% Paired model comparisons
comparisonPairs = [ ...
    1 2; ... % baseline vs P90
    1 3; ... % baseline vs deep-core fraction
    1 4; ... % baseline vs combined two-feature model
    2 4; ... % P90 vs P90+deep-core
    3 4; ... % deep-core vs combined two-feature model
    4 5; ... % two-feature vs three-feature model
    2 5];    % P90 vs full candidate model
nPairs = size(comparisonPairs,1);
ReferenceModel = cell(nPairs,1);
ComparisonModel = cell(nPairs,1);
DeltaAUC = nan(nPairs,1);
DeltaAUC_CI_Lower = nan(nPairs,1);
DeltaAUC_CI_Upper = nan(nPairs,1);
ProbabilityDeltaAUCPositive = nan(nPairs,1);
DeltaBrier = nan(nPairs,1);
DeltaBrier_CI_Lower = nan(nPairs,1);
DeltaBrier_CI_Upper = nan(nPairs,1);
ProbabilityDeltaBrierNegative = nan(nPairs,1);
MeanRepeatDeltaAUC = nan(nPairs,1);
SDRepeatDeltaAUC = nan(nPairs,1);

for p = 1:nPairs
    ref = comparisonPairs(p,1);
    cmp = comparisonPairs(p,2);
    ReferenceModel{p} = modelNames{ref};
    ComparisonModel{p} = modelNames{cmp};
    probRef = SubjectMeanPrediction(:,ref);
    probCmp = SubjectMeanPrediction(:,cmp);
    [dAUC,dBrier] = pairedBootstrapDifferenceLocal( ...
        Outcome,probRef,probCmp,bootstrapIterations);
    DeltaAUC(p) = SubjectMeanOOFAUC(cmp)-SubjectMeanOOFAUC(ref);
    DeltaAUC_CI_Lower(p) = percentileLocal(dAUC,2.5);
    DeltaAUC_CI_Upper(p) = percentileLocal(dAUC,97.5);
    ProbabilityDeltaAUCPositive(p) = mean(dAUC>0);
    DeltaBrier(p) = SubjectMeanBrier(cmp)-SubjectMeanBrier(ref);
    DeltaBrier_CI_Lower(p) = percentileLocal(dBrier,2.5);
    DeltaBrier_CI_Upper(p) = percentileLocal(dBrier,97.5);
    ProbabilityDeltaBrierNegative(p) = mean(dBrier<0);
    repeatDelta = repeatAUCMatrix(:,cmp)-repeatAUCMatrix(:,ref);
    MeanRepeatDeltaAUC(p) = mean(repeatDelta);
    SDRepeatDeltaAUC(p) = std(repeatDelta,0);
end
pairwiseResults = table(ReferenceModel,ComparisonModel,DeltaAUC, ...
    DeltaAUC_CI_Lower,DeltaAUC_CI_Upper, ...
    ProbabilityDeltaAUCPositive,DeltaBrier, ...
    DeltaBrier_CI_Lower,DeltaBrier_CI_Upper, ...
    ProbabilityDeltaBrierNegative,MeanRepeatDeltaAUC, ...
    SDRepeatDeltaAUC);

%% Coefficient stability
coefficientLong = table(CoefModel,CoefRepeat,CoefFold,CoefName, ...
    CoefValue,Converged,'VariableNames',{'ModelName','Repeat','Fold', ...
    'Coefficient','Value','Converged'});
uniqueKeys = unique(strcat(CoefModel,'|',CoefName));
CoefSummaryModel = cell(numel(uniqueKeys),1);
Coefficient = cell(numel(uniqueKeys),1);
NTrainingFits = zeros(numel(uniqueKeys),1);
MedianCoefficient = nan(numel(uniqueKeys),1);
Q1Coefficient = nan(numel(uniqueKeys),1);
Q3Coefficient = nan(numel(uniqueKeys),1);
MinCoefficient = nan(numel(uniqueKeys),1);
MaxCoefficient = nan(numel(uniqueKeys),1);
PositiveSignFraction = nan(numel(uniqueKeys),1);
DominantSignConsistency = nan(numel(uniqueKeys),1);

for k = 1:numel(uniqueKeys)
    parts = strsplit(uniqueKeys{k},'|');
    CoefSummaryModel{k} = parts{1};
    Coefficient{k} = parts{2};
    use = strcmp(CoefModel,parts{1}) & strcmp(CoefName,parts{2});
    value = CoefValue(use);
    NTrainingFits(k) = numel(value);
    MedianCoefficient(k) = median(value);
    Q1Coefficient(k) = percentileLocal(value,25);
    Q3Coefficient(k) = percentileLocal(value,75);
    MinCoefficient(k) = min(value);
    MaxCoefficient(k) = max(value);
    PositiveSignFraction(k) = mean(value>0);
    DominantSignConsistency(k) = max( ...
        PositiveSignFraction(k),1-PositiveSignFraction(k));
end
coefficientResults = table(CoefSummaryModel,Coefficient,NTrainingFits, ...
    MedianCoefficient,Q1Coefficient,Q3Coefficient,MinCoefficient, ...
    MaxCoefficient,PositiveSignFraction,DominantSignConsistency, ...
    'VariableNames',{'ModelName','Coefficient','NTrainingFits', ...
    'MedianCoefficient','Q1Coefficient','Q3Coefficient', ...
    'MinCoefficient','MaxCoefficient','PositiveSignFraction', ...
    'DominantSignConsistency'});

%% Correlation and VIF diagnostics
candidateNames = {'Core3mmT1CEP90','P90DeepCoreFraction', ...
    'P90MeanDistanceToCoreCentroidMM'};
candidateMatrix = [Core3mmT1CEP90,P90DeepCoreFraction, ...
    P90MeanDistanceToCoreCentroidMM];
correlationMatrix = spearmanMatrixLocal(candidateMatrix);
CorrelationFeature1 = {};
CorrelationFeature2 = {};
SpearmanRho = [];
for i = 1:numel(candidateNames)
    for j = i+1:numel(candidateNames)
        CorrelationFeature1{end+1,1} = candidateNames{i}; %#ok<AGROW>
        CorrelationFeature2{end+1,1} = candidateNames{j}; %#ok<AGROW>
        SpearmanRho(end+1,1) = correlationMatrix(i,j); %#ok<AGROW>
    end
end
correlationTable = table(CorrelationFeature1,CorrelationFeature2, ...
    SpearmanRho);

VIFPredictor = candidateNames';
VIF = vifLocal(candidateMatrix);
vifTable = table(VIFPredictor,VIF);

%% Subject-level prediction export
predictionTable = table(SubjectID,TumorGrade,Codel1p19q,Outcome, ...
    WTVolumeML,Core3mmT1CEP90,P90DeepCoreFraction, ...
    P90MeanDistanceToCoreCentroidMM);
for model = 1:nModels
    predictionTable.([modelNames{model} '_MeanOOFProbability']) = ...
        SubjectMeanPrediction(:,model);
    predictionTable.([modelNames{model} '_MajorityClass']) = ...
        SubjectMajorityClass(:,model);
end

Repeat = [];
RepeatModel = {};
RepeatAUC = [];
RepeatBrier = [];
for model = 1:nModels
    Repeat = [Repeat;(1:nRepeats)']; %#ok<AGROW>
    RepeatModel = [RepeatModel;repmat(modelNames(model),nRepeats,1)]; %#ok<AGROW>
    RepeatAUC = [RepeatAUC;repeatAUCMatrix(:,model)]; %#ok<AGROW>
    RepeatBrier = [RepeatBrier;repeatBrierMatrix(:,model)]; %#ok<AGROW>
end
repeatResults = table(RepeatModel,Repeat,RepeatAUC,RepeatBrier, ...
    'VariableNames',{'ModelName','Repeat','AUC','BrierScore'});

%% Figures
makeROCComparisonFigure(Outcome,SubjectMeanPrediction,modelNames, ...
    figureRoot);
makePerformanceFigure(modelResults,figureRoot);
makeCoefficientFigure(coefficientResults,figureRoot);

%% Workbook tables
Metric = {'Subjects';'Co-deleted';'Non co-deleted';'Models'; ...
    'CV folds';'CV repeats';'Training fits per model'; ...
    'Bootstrap iterations'};
Count = [n;nnz(Outcome);nnz(~Outcome);nModels;nFolds;nRepeats; ...
    nFolds*nRepeats;bootstrapIterations];
summaryTable = table(Metric,Count);

Item = {'Workbook';'Primary comparison';'Primary performance unit'; ...
    'Cross-validation';'Standardization';'Threshold selection'; ...
    'Uncertainty';'Model selection';'Generated'};
Value = {'UTSW_Core3mmT1CEModelComparison.xlsx'; ...
    'Model1 T1CE P90 versus Model3 T1CE P90 plus deep-core fraction'; ...
    'One mean out-of-fold probability per subject across 20 repeats'; ...
    sprintf('Repeated stratified %d-fold x %d repeats',nFolds,nRepeats); ...
    'Training-fold mean and SD only'; ...
    'Training-fold Youden threshold only'; ...
    sprintf('%d subject-level stratified bootstrap replicates',bootstrapIterations); ...
    'Five models were fixed before this comparison; no feature selection'; ...
    runTime};
readMe = table(Item,Value);

Setting = {'CodeVersion';'RunTime';'FinalCohortWorkbook'; ...
    'TailWorkbook';'OutputWorkbook';'FigureRoot';'Folds';'Repeats'; ...
    'BootstrapIterations';'RandomSeed';'ModelNames'};
SettingValue = {versionText;runTime;finalCohortWorkbook;tailWorkbook; ...
    outputWorkbook;figureRoot;num2str(nFolds);num2str(nRepeats); ...
    num2str(bootstrapIterations);num2str(randomSeed); ...
    strjoin(modelNames,' | ')};
settingsTable = table(Setting,SettingValue);

if exist(outputWorkbook,'file')
    try
        delete(outputWorkbook);
    catch ME
        error('Close the output workbook and rerun.\n%s',ME.message);
    end
end
writetable(readMe,outputWorkbook,'Sheet','00_ReadMe');
writetable(summaryTable,outputWorkbook,'Sheet','01_Summary');
writetable(modelResults,outputWorkbook,'Sheet','02_ModelPerformance');
writetable(pairwiseResults,outputWorkbook,'Sheet','03_PairedComparisons');
writetable(coefficientResults,outputWorkbook,'Sheet','04_CoefficientStability');
writetable(coefficientLong,outputWorkbook,'Sheet','05_CoefficientLong');
writetable(correlationTable,outputWorkbook,'Sheet','06_FeatureCorrelations');
writetable(vifTable,outputWorkbook,'Sheet','07_VIF');
writetable(predictionTable,outputWorkbook,'Sheet','08_SubjectPredictions');
writetable(repeatResults,outputWorkbook,'Sheet','09_RepeatPerformance');
writetable(settingsTable,outputWorkbook,'Sheet','10_Settings');
try
    formatWorkbook(outputWorkbook);
catch ME
    warning('Optional Excel formatting was skipped: %s',ME.message);
end

fprintf('\n============================================================\n');
disp(modelResults);
fprintf('Workbook: %s\n',outputWorkbook);
fprintf('Figures : %s\n',figureRoot);
fprintf('============================================================\n');
end

%% Cross-validation and statistics helpers
function folds = makeRepeatedStratifiedFolds(y,K,R)
folds = zeros(numel(y),R);
for r = 1:R
    pos = find(y); neg = find(~y);
    pos = pos(randperm(numel(pos)));
    neg = neg(randperm(numel(neg)));
    folds(pos,r) = mod((0:numel(pos)-1)',K)+1;
    folds(neg,r) = mod((0:numel(neg)-1)',K)+1;
end
end

function [trainOut,testOut] = standardizeTrainTest( ...
    trainIn,testIn,firstImagingColumn)
trainOut = trainIn;
testOut = testIn;
for c = firstImagingColumn:size(trainIn,2)
    mu = mean(trainIn(:,c));
    sigma = std(trainIn(:,c),0);
    if ~isfinite(sigma) || sigma==0, sigma=1; end
    trainOut(:,c) = (trainIn(:,c)-mu)/sigma;
    testOut(:,c) = (testIn(:,c)-mu)/sigma;
end
trainOut = [ones(size(trainOut,1),1),trainOut];
testOut = [ones(size(testOut,1),1),testOut];
end

function [beta,se,converged] = logisticIRLSLocal(X,y)
beta = zeros(size(X,2),1);
converged = false;
ridge = 1e-8;
for iteration = 1:100
    eta = max(min(X*beta,35),-35);
    mu = 1./(1+exp(-eta));
    weight = max(mu.*(1-mu),1e-8);
    z = eta+(y-mu)./weight;
    XtW = X'.*weight';
    H = XtW*X+ridge*eye(size(X,2));
    betaNew = H\(XtW*z);
    if max(abs(betaNew-beta))<1e-8
        beta = betaNew;
        converged = true;
        break;
    end
    beta = betaNew;
end
eta = max(min(X*beta,35),-35);
mu = 1./(1+exp(-eta));
weight = max(mu.*(1-mu),1e-8);
H = (X'.*weight')*X+ridge*eye(size(X,2));
se = sqrt(max(diag(pinv(H)),0));
end

function p = logisticPredictLocal(X,beta)
eta = max(min(X*beta,35),-35);
p = 1./(1+exp(-eta));
end

function threshold = youdenThresholdLocal(label,score)
[fpr,tpr,thresholds] = rocLocal(label,score);
[~,index] = max(tpr-fpr);
threshold = thresholds(index);
if isinf(threshold), threshold=median(score); end
end

function [intercept,slope] = calibrationLocal(y,p)
p = min(max(p,1e-6),1-1e-6);
logitP = log(p./(1-p));
X = [ones(numel(p),1),logitP];
[beta,~,ok] = logisticIRLSLocal(X,double(y));
if ok
    intercept = beta(1);
    slope = beta(2);
else
    intercept = NaN;
    slope = NaN;
end
end

function [fpr,tpr,thresholds,auc] = rocLocal(label,score)
label = logical(label(:));
score = score(:);
valid = isfinite(score);
label = label(valid); score = score(valid);
P = nnz(label); N = nnz(~label);
if P==0 || N==0, error('ROC requires both outcome classes.'); end
[sortedScore,order] = sort(score,'descend');
sortedLabel = label(order);
starts = find([true;diff(sortedScore)~=0]);
ends = [starts(2:end)-1;numel(sortedScore)];
tp = cumsum(sortedLabel);
fp = cumsum(~sortedLabel);
tpr = [0;tp(ends)/P;1];
fpr = [0;fp(ends)/N;1];
thresholds = [Inf;sortedScore(ends);-Inf];
auc = trapz(fpr,tpr);
end

function [aucBoot,brierBoot] = bootstrapPerformanceLocal(y,p,B)
pos = find(y); neg = find(~y);
aucBoot = nan(B,1); brierBoot = nan(B,1);
for b = 1:B
    index = [pos(randi(numel(pos),numel(pos),1)); ...
        neg(randi(numel(neg),numel(neg),1))];
    [~,~,~,aucBoot(b)] = rocLocal(y(index),p(index));
    brierBoot(b) = mean((p(index)-double(y(index))).^2);
end
end

function [deltaAUC,deltaBrier] = pairedBootstrapDifferenceLocal( ...
    y,pReference,pComparison,B)
pos = find(y); neg = find(~y);
deltaAUC = nan(B,1); deltaBrier = nan(B,1);
for b = 1:B
    index = [pos(randi(numel(pos),numel(pos),1)); ...
        neg(randi(numel(neg),numel(neg),1))];
    [~,~,~,aucReference] = rocLocal(y(index),pReference(index));
    [~,~,~,aucComparison] = rocLocal(y(index),pComparison(index));
    deltaAUC(b) = aucComparison-aucReference;
    brierReference = mean((pReference(index)-double(y(index))).^2);
    brierComparison = mean((pComparison(index)-double(y(index))).^2);
    deltaBrier(b) = brierComparison-brierReference;
end
end

function R = spearmanMatrixLocal(X)
rankX = zeros(size(X));
for c = 1:size(X,2)
    rankX(:,c) = averageRanksLocal(X(:,c));
end
R = corrcoef(rankX);
end

function VIF = vifLocal(X)
p = size(X,2);
VIF = nan(p,1);
for j = 1:p
    y = X(:,j);
    other = X(:,setdiff(1:p,j));
    Z = [ones(size(other,1),1),other];
    beta = Z\y;
    fitted = Z*beta;
    ssResidual = sum((y-fitted).^2);
    ssTotal = sum((y-mean(y)).^2);
    R2 = 1-ssResidual/max(ssTotal,eps);
    VIF(j) = 1/max(1-R2,eps);
end
end

function ranks = averageRanksLocal(x)
[sorted,order] = sort(x);
rankSorted = zeros(size(sorted));
i = 1;
while i<=numel(sorted)
    j = i;
    while j<numel(sorted) && sorted(j+1)==sorted(i), j=j+1; end
    rankSorted(i:j) = (i+j)/2;
    i = j+1;
end
ranks = zeros(size(x));
ranks(order) = rankSorted;
end

function q = percentileLocal(x,p)
x = sort(x(isfinite(x)));
if isempty(x), q=NaN; return; end
position = 1+(numel(x)-1)*p/100;
lo = floor(position); hi = ceil(position);
if lo==hi
    q = x(lo);
else
    q = x(lo)+(position-lo)*(x(hi)-x(lo));
end
end

%% Figures
function makeROCComparisonFigure(y,P,names,folder)
fig = figure('Visible','off','Color','w','Position',[100 100 1050 800]);
hold on; colors = lines(numel(names)); labels = cell(numel(names),1);
for m = 1:numel(names)
    [xroc,yroc,~,auc] = rocLocal(y,P(:,m));
    plot(xroc,yroc,'LineWidth',1.8,'Color',colors(m,:));
    labels{m} = sprintf('%s AUC %.3f',names{m},auc);
end
plot([0 1],[0 1],'k--');axis square;grid on;
xlabel('False-positive rate');ylabel('True-positive rate');
title('Subject-mean out-of-fold ROC curves');
legend(labels,'Location','southeast','Interpreter','none');
print(fig,fullfile(folder,'ROC_Model_Comparison.png'),'-dpng','-r160');
close(fig);
end

function makePerformanceFigure(T,folder)
T = sortrows(T,'SubjectMeanOOFAUC','descend');
fig = figure('Visible','off','Color','w','Position',[100 100 1200 700]);
subplot(1,2,1);
barh(T.SubjectMeanOOFAUC);
set(gca,'YTick',1:height(T),'YTickLabel',T.ModelName, ...
    'TickLabelInterpreter','none');
xlim([0.4 1]);grid on;xlabel('Subject-mean OOF AUC');
subplot(1,2,2);
barh(T.SubjectMeanBrier);
set(gca,'YTick',1:height(T),'YTickLabel',T.ModelName, ...
    'TickLabelInterpreter','none');
grid on;xlabel('Brier score, lower is better');
print(fig,fullfile(folder,'Model_Performance.png'),'-dpng','-r160');
close(fig);
end

function makeCoefficientFigure(T,folder)
use = ~strcmp(T.Coefficient,'Intercept');
T = T(use,:);
fig = figure('Visible','off','Color','w','Position',[100 100 1300 800]);
labels = strcat(T.ModelName,' / ',T.Coefficient);
errorbar(T.MedianCoefficient,1:height(T), ...
    T.MedianCoefficient-T.Q1Coefficient, ...
    T.Q3Coefficient-T.MedianCoefficient,'horizontal','o');
set(gca,'YTick',1:height(T),'YTickLabel',labels, ...
    'TickLabelInterpreter','none');
line([0 0],ylim,'Color','k','LineStyle','--');grid on;
xlabel('Standardized coefficient, median and IQR across folds');
print(fig,fullfile(folder,'Coefficient_Stability.png'),'-dpng','-r160');
close(fig);
end

%% I/O helpers
function assertVariables(T,names,sheetName)
for i = 1:numel(names)
    if ~ismember(names{i},T.Properties.VariableNames)
        error('Column %s is missing from %s.',names{i},sheetName);
    end
end
end

function x = toCellText(v)
n = numel(v); x = repmat({''},n,1);
if iscell(v)
    for i = 1:n
        q = v{i};
        if ischar(q), x{i}=q;
        elseif isstring(q), x{i}=char(q);
        elseif isnumeric(q)&&~isempty(q)&&isfinite(q), x{i}=num2str(q);
        end
    end
elseif isstring(v)||iscategorical(v)
    x = cellstr(v);
elseif ischar(v)
    x = cellstr(v);
elseif isnumeric(v)
    for i=1:n,if isfinite(v(i)),x{i}=num2str(v(i));end,end
end
end

function x = upperCellText(v)
x = toCellText(v);
for i=1:numel(x),x{i}=upper(x{i});end
end

function x = lowerCellText(v)
x = toCellText(v);
for i=1:numel(x),x{i}=lower(strtrim(x{i}));end
end

function formatWorkbook(path)
if ~ispc, return; end
xl=[];wb=[];
try
    xl=actxserver('Excel.Application');
    xl.DisplayAlerts=false;
    wb=xl.Workbooks.Open(path);
    keep={'00_ReadMe','01_Summary','02_ModelPerformance', ...
        '03_PairedComparisons','04_CoefficientStability', ...
        '05_CoefficientLong','06_FeatureCorrelations','07_VIF', ...
        '08_SubjectPredictions','09_RepeatPerformance','10_Settings'};
    for i=wb.Worksheets.Count:-1:1
        ws=wb.Worksheets.Item(i);
        if ~any(strcmp(char(ws.Name),keep)),ws.Delete;end
    end
    for i=1:numel(keep)
        ws=wb.Worksheets.Item(keep{i});
        used=ws.UsedRange;
        ws.Rows.Item(1).Font.Bold=true;
        ws.Rows.Item(1).Interior.Color=hex2dec('D9EAF7');
        used.Columns.AutoFit;
        for c=1:used.Columns.Count
            if ws.Columns.Item(c).ColumnWidth>55
                ws.Columns.Item(c).ColumnWidth=55;
            end
        end
        ws.Activate;
        xl.ActiveWindow.SplitRow=1;
        xl.ActiveWindow.FreezePanes=true;
        used.AutoFilter;
    end
    wb.Save;wb.Close(false);xl.Quit;
catch ME
    try,if ~isempty(wb),wb.Close(false);end,catch,end
    try,if ~isempty(xl),xl.Quit;end,catch,end
    rethrow(ME);
end
end
