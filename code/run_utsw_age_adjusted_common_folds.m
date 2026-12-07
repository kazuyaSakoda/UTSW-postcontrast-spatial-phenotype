function results = run_utsw_age_adjusted_common_folds( ...
    finalCohortWorkbook, metadataWorkbook, tailWorkbook, outputWorkbook, useParallel)
% RUN_UTSW_AGE_ADJUSTED_COMMON_FOLDS
% MATLAB R2019a compatible.
%
% Purpose
% -------
% Recalculates age-adjusted sensitivity models using EXACTLY THE SAME
% repeated stratified cross-validation fold assignments for every model.
% This permits valid paired, patient-level comparisons of out-of-fold
% predictions, including Delta AUC and Delta Brier score.
%
% Cross-validation
% ----------------
%   Stratified 5-fold CV x 20 repeats
%   Identical fold assignments across all models
%   Training-fold-only standardization
%   One OOF probability per patient per repeat
%   20 OOF probabilities averaged to one subject-level prediction
%
% Bootstrap
% ---------
%   5,000 outcome-stratified patient-level bootstrap replicates
%   Predictions from all models remain paired within each resample
%
% Default inputs
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_Glioma_Metadata-2-1.xlsx
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx
%
% Default output
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_AgeAdjusted_CommonFolds.xlsx
%
% Output sheets
%  00_Config
%  01_FoldAssignments
%  02_SubjectPredictions
%  03_ModelPerformance
%  04_PairedComparisons
%  05_ModelSpecifications
%
% Models
%  M0 Age + log(WT volume)
%  M1 M0 + Core3mm T1CE P90
%  M2 M0 + P90 deep-core fraction
%  M3 M0 + Core3mm T1CE P90 + P90 deep-core fraction
%  M4 Age + grade 3 + log(WT volume)
%  M5 M4 + Core3mm T1CE P90 + P90 deep-core fraction
%  M6 Grade 3 + log(WT volume) + Core3mm T1CE P90
%  M7 Grade 3 + log(WT volume) + Core3mm T1CE P90 + P90 deep-core fraction
%
% Primary reviewer-relevant comparison
%  M1 versus M3: incremental value of deep-core fraction after adjustment
%  for age and log(WT volume).

%% Defaults
if nargin < 1 || isempty(finalCohortWorkbook)
    finalCohortWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx';
end
if nargin < 2 || isempty(metadataWorkbook)
    metadataWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_Glioma_Metadata-2-1.xlsx';
end
if nargin < 3 || isempty(tailWorkbook)
    tailWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx';
end
if nargin < 4 || isempty(outputWorkbook)
    outputWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_AgeAdjusted_CommonFolds.xlsx';
end
if nargin < 5 || isempty(useParallel)
    useParallel = true;
end

cfg.RandomSeed = 20261205;
cfg.Folds = 5;
cfg.Repeats = 20;
cfg.BootstrapReplicates = 5000;
cfg.MaxIRLSIterations = 100;
cfg.IRLSTolerance = 1e-8;
cfg.RidgeEpsilon = 1e-8;

for p = {finalCohortWorkbook, metadataWorkbook, tailWorkbook}
    if ~exist(p{1}, 'file')
        error('Required file not found:\n%s', p{1});
    end
end
rng(cfg.RandomSeed, 'twister');

%% Read and align data
finalSheet = chooseSheet(finalCohortWorkbook, ...
    {'02_FinalManifest','03_IncludedCases'});
F = readtable(finalCohortWorkbook, 'Sheet', finalSheet);
if ismember('FinalAnalysisReady', F.Properties.VariableNames)
    F = F(logical(F.FinalAnalysisReady), :);
end
F.SubjectID = upperCellText(F.SubjectID);

M = readtable(metadataWorkbook);
metadataID = findVariable(M, {'SubjectID','Subject_ID','Subject ID'});
M.SubjectID_JOIN = upperCellText(M.(metadataID));
[found, order] = ismember(F.SubjectID, M.SubjectID_JOIN);
if ~all(found)
    error('Metadata missing for: %s', strjoin(F.SubjectID(~found), ' | '));
end
M = M(order, :);

T = readtable(tailWorkbook, 'Sheet', '02_SubjectFeatures');
T.SubjectID = upperCellText(T.SubjectID);
[found, order] = ismember(F.SubjectID, T.SubjectID);
if ~all(found)
    error('Tail-feature workbook is missing final-cohort subjects.');
end
T = T(order, :);

subjectID = F.SubjectID;
y = normalizeOutcome(F.Codel1p19q);
age = numericColumn(M.(findVariable(M, ...
    {'AgeAtImaging','Age_at_Imaging','Age at Imaging'})));
grade3 = double(F.TumorGrade == 3);
logVolume = log(double(F.WTVolumeML));
p90 = double(T.Core3mmT1CEP90);
deep = double(T.P90DeepCoreFraction);
n = numel(y);

allInputs = [age grade3 logVolume p90 deep];
if any(~isfinite(allInputs(:)))
    error('Age, grade, volume, P90, or deep-core fraction contains non-finite values.');
end

%% Define models
modelNames = { ...
    'M0_AgeVolume'; ...
    'M1_AgeVolume_P90'; ...
    'M2_AgeVolume_Deep'; ...
    'M3_AgeVolume_P90_Deep'; ...
    'M4_AgeGradeVolume'; ...
    'M5_AgeGradeVolume_P90_Deep'; ...
    'M6_GradeVolume_P90'; ...
    'M7_GradeVolume_P90_Deep'};

modelDescription = { ...
    'Age + natural logarithm of whole-tumor volume'; ...
    'M0 + Core3mm T1CE P90'; ...
    'M0 + P90 deep-core fraction'; ...
    'M0 + Core3mm T1CE P90 + P90 deep-core fraction'; ...
    'Age + grade 3 status + natural logarithm of whole-tumor volume'; ...
    'M4 + Core3mm T1CE P90 + P90 deep-core fraction'; ...
    'Grade 3 status + natural logarithm of whole-tumor volume + Core3mm T1CE P90'; ...
    'M6 + P90 deep-core fraction'};

X = cell(8,1);
X{1} = [age logVolume];
X{2} = [age logVolume p90];
X{3} = [age logVolume deep];
X{4} = [age logVolume p90 deep];
X{5} = [age grade3 logVolume];
X{6} = [age grade3 logVolume p90 deep];
X{7} = [grade3 logVolume p90];
X{8} = [grade3 logVolume p90 deep];

%% Generate ONE common set of fold assignments
foldAssignments = zeros(n, cfg.Repeats);
for rep = 1:cfg.Repeats
    foldAssignments(:,rep) = makeStratifiedFolds( ...
        y, cfg.Folds, cfg.RandomSeed + rep);
end

foldTable = table(subjectID, y, 'VariableNames', {'SubjectID','Outcome'});
for rep = 1:cfg.Repeats
    foldTable.(sprintf('Repeat%02d',rep)) = foldAssignments(:,rep);
end

%% Parallel setup
parallelUsed = false;
if useParallel && license('test','Distrib_Computing_Toolbox')
    try
        pool = gcp('nocreate');
        if isempty(pool), parpool('local'); end
        parallelUsed = true;
    catch ME
        warning('Parallel pool unavailable; using serial execution: %s', ME.message);
    end
end

%% Fit all models using identical folds
numberModels = numel(modelNames);
allRepeatPredictions = cell(numberModels,1);
if parallelUsed
    parfor modelIndex = 1:numberModels
        allRepeatPredictions{modelIndex} = repeatedOOFWithFixedFolds( ...
            y, X{modelIndex}, foldAssignments, cfg);
    end
else
    for modelIndex = 1:numberModels
        allRepeatPredictions{modelIndex} = repeatedOOFWithFixedFolds( ...
            y, X{modelIndex}, foldAssignments, cfg);
    end
end

meanOOF = zeros(n, numberModels);
for modelIndex = 1:numberModels
    meanOOF(:,modelIndex) = mean(allRepeatPredictions{modelIndex}, 2);
end

%% Subject-level predictions output
subjectPredictions = table(subjectID, y, age, grade3, logVolume, p90, deep, ...
    'VariableNames', {'SubjectID','Outcome','Age','Grade3','LogWTVolume', ...
    'Core3mmT1CEP90','P90DeepCoreFraction'});
for modelIndex = 1:numberModels
    subjectPredictions.([modelNames{modelIndex} '_MeanOOFProbability']) = ...
        meanOOF(:,modelIndex);
end

%% Model performance with bootstrap CIs
performanceRows = cell(numberModels, 11);
for modelIndex = 1:numberModels
    probability = meanOOF(:,modelIndex);
    [aucCI, brierCI] = bootstrapPerformance( ...
        y, probability, cfg.BootstrapReplicates, ...
        cfg.RandomSeed + 1000 + modelIndex);
    [calibrationIntercept, calibrationSlope] = ...
        calibrationLocal(y, probability, cfg);
    performanceRows(modelIndex,:) = { ...
        modelNames{modelIndex}, modelDescription{modelIndex}, ...
        aucLocal(y, probability), aucCI(1), aucCI(2), ...
        brierLocal(y, probability), brierCI(1), brierCI(2), ...
        calibrationIntercept, calibrationSlope, size(X{modelIndex},2)};
end
modelPerformance = cell2table(performanceRows, 'VariableNames', { ...
    'Model','Specification','AUC','AUC_CI_Lower','AUC_CI_Upper', ...
    'BrierScore','Brier_CI_Lower','Brier_CI_Upper', ...
    'CalibrationIntercept','CalibrationSlope','PredictorCount'});

%% Paired patient-level bootstrap comparisons
% Each comparison uses predictions from models trained/evaluated on the
% same folds. Patient-level predictions remain paired in every bootstrap.
comparisonDefinition = { ...
    'M0_AgeVolume','M1_AgeVolume_P90',1,2,'P90 added to age-volume baseline'; ...
    'M0_AgeVolume','M2_AgeVolume_Deep',1,3,'Deep fraction added to age-volume baseline'; ...
    'M1_AgeVolume_P90','M3_AgeVolume_P90_Deep',2,4,'Deep fraction added after P90 (primary age-adjusted comparison)'; ...
    'M2_AgeVolume_Deep','M3_AgeVolume_P90_Deep',3,4,'P90 added after deep fraction'; ...
    'M4_AgeGradeVolume','M5_AgeGradeVolume_P90_Deep',5,6,'Both imaging features added to age-grade-volume baseline'; ...
    'M6_GradeVolume_P90','M7_GradeVolume_P90_Deep',7,8,'Deep fraction added after P90 in original grade-volume framework'};

pairedRows = cell(size(comparisonDefinition,1), 11);
for comparisonIndex = 1:size(comparisonDefinition,1)
    referenceIndex = comparisonDefinition{comparisonIndex,3};
    comparisonModelIndex = comparisonDefinition{comparisonIndex,4};
    pairedResult = pairedBootstrap( ...
        y, meanOOF(:,referenceIndex), meanOOF(:,comparisonModelIndex), ...
        cfg.BootstrapReplicates, cfg.RandomSeed + 2000 + comparisonIndex);
    pairedRows(comparisonIndex,:) = { ...
        comparisonDefinition{comparisonIndex,1}, ...
        comparisonDefinition{comparisonIndex,2}, ...
        comparisonDefinition{comparisonIndex,5}, ...
        pairedResult.DeltaAUC, pairedResult.DeltaAUC_CI(1), ...
        pairedResult.DeltaAUC_CI(2), pairedResult.ProbabilityAUCPositive, ...
        pairedResult.DeltaBrier, pairedResult.DeltaBrier_CI(1), ...
        pairedResult.DeltaBrier_CI(2), pairedResult.ProbabilityBrierNegative};
end
pairedComparisons = cell2table(pairedRows, 'VariableNames', { ...
    'ReferenceModel','ComparisonModel','Interpretation','DeltaAUC', ...
    'DeltaAUC_CI_Lower','DeltaAUC_CI_Upper', ...
    'ProbabilityDeltaAUCPositive','DeltaBrier', ...
    'DeltaBrier_CI_Lower','DeltaBrier_CI_Upper', ...
    'ProbabilityDeltaBrierNegative'});

%% Specifications and configuration
modelSpecifications = table(modelNames, modelDescription, ...
    cellfun(@(matrix)size(matrix,2), X), ...
    'VariableNames', {'Model','Specification','PredictorCount'});

configItem = { ...
    'RandomSeed';'Folds';'Repeats';'BootstrapReplicates'; ...
    'CommonFoldAssignments';'TrainingOnlyStandardization'; ...
    'SubjectLevelPrediction';'ParallelUsed'};
configValue = { ...
    num2str(cfg.RandomSeed);num2str(cfg.Folds);num2str(cfg.Repeats); ...
    num2str(cfg.BootstrapReplicates);'Yes, identical across all models'; ...
    'Yes';'Mean of 20 OOF probabilities per patient'; ...
    mat2str(parallelUsed)};
configTable = table(configItem, configValue, ...
    'VariableNames', {'Item','Value'});

%% Write workbook
if exist(outputWorkbook, 'file')
    try
        delete(outputWorkbook);
    catch ME
        error('Close the output workbook and rerun. %s', ME.message);
    end
end
writetable(configTable, outputWorkbook, 'Sheet', '00_Config');
writetable(foldTable, outputWorkbook, 'Sheet', '01_FoldAssignments');
writetable(subjectPredictions, outputWorkbook, 'Sheet', '02_SubjectPredictions');
writetable(modelPerformance, outputWorkbook, 'Sheet', '03_ModelPerformance');
writetable(pairedComparisons, outputWorkbook, 'Sheet', '04_PairedComparisons');
writetable(modelSpecifications, outputWorkbook, 'Sheet', '05_ModelSpecifications');

results = struct( ...
    'OutputWorkbook', outputWorkbook, ...
    'FoldAssignments', foldTable, ...
    'SubjectPredictions', subjectPredictions, ...
    'ModelPerformance', modelPerformance, ...
    'PairedComparisons', pairedComparisons, ...
    'ModelSpecifications', modelSpecifications);

fprintf('\nAge-adjusted common-fold analysis completed.\n');
fprintf('Output: %s\n\n', outputWorkbook);
disp(modelPerformance);
disp(pairedComparisons);
end

%% Repeated OOF prediction using supplied immutable fold matrix
function predictions = repeatedOOFWithFixedFolds(y, X, foldAssignments, cfg)
n = numel(y);
repeats = size(foldAssignments,2);
predictions = nan(n,repeats);
for rep = 1:repeats
    folds = foldAssignments(:,rep);
    for fold = 1:cfg.Folds
        test = folds == fold;
        train = ~test;
        [trainingZ, testZ] = standardizeTrainTestMatrix(X(train,:), X(test,:));
        designTraining = [ones(nnz(train),1) trainingZ];
        designTest = [ones(nnz(test),1) testZ];
        coefficients = fitLogisticIRLS(designTraining, y(train), cfg);
        predictions(test,rep) = sigmoid(designTest * coefficients);
    end
end
if any(~isfinite(predictions(:)))
    error('At least one OOF prediction is missing or non-finite.');
end
end

function [trainingZ, testZ] = standardizeTrainTestMatrix(training, test)
meanTraining = mean(training,1);
standardDeviation = std(training,0,1);
standardDeviation(~isfinite(standardDeviation) | standardDeviation <= 1e-12) = 1;
trainingZ = (training - meanTraining) ./ standardDeviation;
testZ = (test - meanTraining) ./ standardDeviation;
end

function coefficients = fitLogisticIRLS(X, y, cfg)
y = double(y(:));
coefficients = zeros(size(X,2),1);
for iteration = 1:cfg.MaxIRLSIterations
    linearPredictor = X * coefficients;
    probability = sigmoid(linearPredictor);
    weight = max(probability .* (1-probability), 1e-8);
    workingResponse = linearPredictor + (y-probability)./weight;
    information = X' * (X .* weight) + ...
        cfg.RidgeEpsilon * eye(size(X,2));
    score = X' * (weight .* workingResponse);
    newCoefficients = information \ score;
    if max(abs(newCoefficients-coefficients)) < cfg.IRLSTolerance
        coefficients = newCoefficients;
        return;
    end
    coefficients = newCoefficients;
end
end

function probability = sigmoid(value)
value = max(min(value,35),-35);
probability = 1 ./ (1 + exp(-value));
end

%% Stratified common folds
function folds = makeStratifiedFolds(y, numberFolds, seed)
rng(seed, 'twister');
folds = zeros(numel(y),1);
for outcomeValue = [false true]
    indices = find(y == outcomeValue);
    indices = indices(randperm(numel(indices)));
    assignment = mod((0:numel(indices)-1)', numberFolds) + 1;
    folds(indices) = assignment;
end
end

%% Metrics
function auc = aucLocal(y, score)
y = logical(y(:));
score = double(score(:));
valid = isfinite(score);
y = y(valid);
score = score(valid);
positive = score(y);
negative = score(~y);
if isempty(positive) || isempty(negative)
    auc = NaN;
    return;
end
ranks = averageRanks([positive; negative]);
numberPositive = numel(positive);
numberNegative = numel(negative);
auc = (sum(ranks(1:numberPositive)) - ...
    numberPositive*(numberPositive+1)/2) / ...
    (numberPositive*numberNegative);
end

function ranks = averageRanks(values)
[sortedValues, order] = sort(values);
ranks = zeros(size(values));
index = 1;
while index <= numel(values)
    finalIndex = index;
    while finalIndex < numel(values) && ...
            sortedValues(finalIndex+1) == sortedValues(index)
        finalIndex = finalIndex + 1;
    end
    ranks(order(index:finalIndex)) = (index+finalIndex)/2;
    index = finalIndex + 1;
end
end

function value = brierLocal(y, probability)
value = mean((double(y)-double(probability)).^2);
end

function [intercept, slope] = calibrationLocal(y, probability, cfg)
probability = min(max(probability,1e-6),1-1e-6);
logitProbability = log(probability ./ (1-probability));
coefficients = fitLogisticIRLS( ...
    [ones(numel(y),1) logitProbability], y, cfg);
intercept = coefficients(1);
slope = coefficients(2);
end

%% Bootstrap
function [aucCI, brierCI] = bootstrapPerformance(y, probability, B, seed)
rng(seed,'twister');
positive = find(y);
negative = find(~y);
aucValues = nan(B,1);
brierValues = nan(B,1);
for b = 1:B
    indices = [ ...
        positive(randi(numel(positive),numel(positive),1)); ...
        negative(randi(numel(negative),numel(negative),1))];
    aucValues(b) = aucLocal(y(indices), probability(indices));
    brierValues(b) = brierLocal(y(indices), probability(indices));
end
aucCI = [percentileLocal(aucValues,2.5), percentileLocal(aucValues,97.5)];
brierCI = [percentileLocal(brierValues,2.5), ...
    percentileLocal(brierValues,97.5)];
end

function result = pairedBootstrap(y, referenceProbability, comparisonProbability, B, seed)
rng(seed,'twister');
positive = find(y);
negative = find(~y);
deltaAUC = nan(B,1);
deltaBrier = nan(B,1);
for b = 1:B
    indices = [ ...
        positive(randi(numel(positive),numel(positive),1)); ...
        negative(randi(numel(negative),numel(negative),1))];
    deltaAUC(b) = aucLocal(y(indices), comparisonProbability(indices)) - ...
        aucLocal(y(indices), referenceProbability(indices));
    deltaBrier(b) = brierLocal(y(indices), comparisonProbability(indices)) - ...
        brierLocal(y(indices), referenceProbability(indices));
end
result.DeltaAUC = aucLocal(y,comparisonProbability) - ...
    aucLocal(y,referenceProbability);
result.DeltaAUC_CI = [percentileLocal(deltaAUC,2.5), ...
    percentileLocal(deltaAUC,97.5)];
result.ProbabilityAUCPositive = mean(deltaAUC > 0);
result.DeltaBrier = brierLocal(y,comparisonProbability) - ...
    brierLocal(y,referenceProbability);
result.DeltaBrier_CI = [percentileLocal(deltaBrier,2.5), ...
    percentileLocal(deltaBrier,97.5)];
result.ProbabilityBrierNegative = mean(deltaBrier < 0);
end

%% Input helpers
function sheet = chooseSheet(path, candidates)
[~, sheets] = xlsfinfo(path);
for i = 1:numel(candidates)
    if any(strcmp(sheets,candidates{i}))
        sheet = candidates{i};
        return;
    end
end
error('Required final-cohort sheet was not found in %s.', path);
end

function name = findVariable(T, candidates)
variables = T.Properties.VariableNames;
for i = 1:numel(candidates)
    validName = matlab.lang.makeValidName(candidates{i});
    index = find(strcmpi(variables,candidates{i}) | ...
        strcmpi(variables,validName),1);
    if ~isempty(index)
        name = variables{index};
        return;
    end
end
error('Required variable was not found. Tried: %s', ...
    strjoin(candidates,' | '));
end

function outcome = normalizeOutcome(values)
if islogical(values)
    outcome = values(:);
elseif isnumeric(values)
    outcome = double(values(:)) == 1;
else
    text = lowerCellText(values);
    outcome = strcmp(text,'co-deleted') | strcmp(text,'codeleted') | ...
        strcmp(text,'true') | strcmp(text,'1');
end
end

function values = numericColumn(input)
if isnumeric(input)
    values = double(input(:));
else
    text = toCellText(input);
    values = nan(numel(text),1);
    for i = 1:numel(text)
        values(i) = str2double(text{i});
    end
end
end

function text = toCellText(values)
if iscell(values)
    text = cell(size(values));
    for i = 1:numel(values)
        item = values{i};
        if ischar(item)
            text{i} = item;
        elseif isstring(item)
            text{i} = char(item);
        elseif isnumeric(item) && isscalar(item) && isfinite(item)
            text{i} = num2str(item);
        else
            text{i} = '';
        end
    end
elseif isstring(values) || iscategorical(values)
    text = cellstr(values);
elseif ischar(values)
    text = cellstr(values);
elseif isnumeric(values)
    text = arrayfun(@num2str, values, 'UniformOutput', false);
else
    text = cellstr(string(values));
end
text = text(:);
end

function text = upperCellText(values)
text = toCellText(values);
for i = 1:numel(text)
    text{i} = upper(strtrim(text{i}));
end
end

function text = lowerCellText(values)
text = toCellText(values);
for i = 1:numel(text)
    text{i} = lower(strtrim(text{i}));
end
end

function q = percentileLocal(values, percentile)
values = sort(values(isfinite(values)));
position = 1 + (numel(values)-1)*percentile/100;
lowerIndex = floor(position);
upperIndex = ceil(position);
if lowerIndex == upperIndex
    q = values(lowerIndex);
else
    q = values(lowerIndex) + ...
        (position-lowerIndex)*(values(upperIndex)-values(lowerIndex));
end
end
