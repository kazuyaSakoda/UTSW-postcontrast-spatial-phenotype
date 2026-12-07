function results = run_utsw_revision_sensitivity_analyses( ...
    finalCohortWorkbook, metadataWorkbook, histogramWorkbook, ...
    tailWorkbook, outputWorkbook, useParallel)
% RUN_UTSW_REVISION_SENSITIVITY_ANALYSES
% MATLAB R2019a compatible.
%
% Reviewer-driven additional analyses for the UTSW-Glioma manuscript.
%
% Analyses
%  1. Threshold robustness: Core thresholds 2, 3, 4 mm x deep thresholds
%     4, 5, 6 mm, using patient-specific T1CE P90 in each core.
%  2. Tumor geometry: geometric deep fraction, geometry-normalized P90 deep localization
%     (difference and ratio), sphericity, elongation, and bounding-box
%     occupancy.
%  3. Age-adjusted/preoperative models: age + log(WT volume), followed by
%     P90, deep-core fraction, geometry enrichment, and combinations.
%  4. Scanner/segmentation sensitivity: field strength, manufacturer, and
%     manual-versus-automated segmentation added one at a time.
%  5. Precontrast-T1 sensitivity: precontrast T1 signal in the same T1CE
%     P90 voxel set, post-minus-precontrast difference, and ratio.
%  6. Optional call to run_utsw_nested_cross_validation.m if the function
%     is on the MATLAB path.
%
% Parallelization
%  - Subject-level NIfTI feature extraction uses PARFOR when
%    Parallel Computing Toolbox is available and useParallel=true.
%  - Compressed NIfTI files are manually expanded in unique worker-local
%    temporary directories to avoid MATLAB R2019a niftiread cleanup races.
%  - Bootstrap/model computations remain serial for deterministic output.
%
% Default inputs
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_Glioma_Metadata-2-1.xlsx
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_SingleFeatureHistograms.xlsx
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx
%
% Default output
%  PATH_TO_OUTPUT_DIRECTORY\UTSW_RevisionSensitivityAnalyses.xlsx
%
% Notes
%  - The primary 3-mm/5-mm definition is not re-optimized. Alternative
%    thresholds are sensitivity analyses only.
%  - Scanner/model covariates are assessed individually to avoid excessive
%    parameterization in a cohort of 124 patients.
%  - The visual T2-FLAIR mismatch sign is not reconstructed here. Existing
%    quantitative T2-FLAIR features remain available in the histogram
%    workbook and should not be described as the visual mismatch sign.

%% Defaults
if nargin<1||isempty(finalCohortWorkbook)
    finalCohortWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx';
end
if nargin<2||isempty(metadataWorkbook)
    metadataWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_Glioma_Metadata-2-1.xlsx';
end
if nargin<3||isempty(histogramWorkbook)
    histogramWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_SingleFeatureHistograms.xlsx';
end
if nargin<4||isempty(tailWorkbook)
    tailWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_Core3mmT1CETail.xlsx';
end
if nargin<5||isempty(outputWorkbook)
    outputWorkbook='PATH_TO_OUTPUT_DIRECTORY\UTSW_RevisionSensitivityAnalyses.xlsx';
end
if nargin<6||isempty(useParallel),useParallel=true;end

cfg.Seed=20261204;
cfg.OuterFolds=5;
cfg.OuterRepeats=20;
cfg.Bootstrap=5000;
cfg.CoreThresholds=[2 3 4];
cfg.DeepThresholds=[4 5 6];
cfg.MaxIRLSIterations=100;
cfg.IRLSTolerance=1e-8;
cfg.RidgeEpsilon=1e-8;
rng(cfg.Seed,'twister');

for p={finalCohortWorkbook,metadataWorkbook,histogramWorkbook,tailWorkbook}
    if ~exist(p{1},'file'),error('Required file not found:\n%s',p{1});end
end

%% Read and align data
sheet=chooseSheet(finalCohortWorkbook,{'02_FinalManifest','03_IncludedCases'});
F=readtable(finalCohortWorkbook,'Sheet',sheet);
if ismember('FinalAnalysisReady',F.Properties.VariableNames)
    F=F(logical(F.FinalAnalysisReady),:);
end
F.SubjectID=upperCellText(F.SubjectID);
M=readtable(metadataWorkbook); % MATLAB may normalize invalid Excel headers; findVariable handles both forms.
metaID=findVariable(M,{'SubjectID','Subject_ID','Subject ID'});
M.SubjectID_JOIN=upperCellText(M.(metaID));
[tf,loc]=ismember(F.SubjectID,M.SubjectID_JOIN);
if ~all(tf),error('Metadata missing for final subjects.');end
M=M(loc,:);
T=readtable(tailWorkbook,'Sheet','02_SubjectFeatures');
T.SubjectID=upperCellText(T.SubjectID);
[tf,loc]=ismember(F.SubjectID,T.SubjectID);
if ~all(tf),error('Tail features missing for final subjects.');end
T=T(loc,:);

subjectID=F.SubjectID;
y=normalizeOutcome(F.Codel1p19q);
grade3=double(F.TumorGrade==3);
logVolume=log(double(F.WTVolumeML));
age=numericColumn(M.(findVariable(M,{'AgeAtImaging','Age_at_Imaging','Age at Imaging'})));
manufacturer=normalizeText(M.(findVariable(M,{'ScannerMake','Scanner_Make','Scanner Make'})));
fieldStrength=numericColumn(M.(findVariable(M,{'ScannerStrength','Scanner_Strength','Scanner Strength'})));
manual=normalizeYesNo(M.(findVariable(M,{'ManuallyRefinedSegmentation','Manually_Refined_Segmentation','Manually Refined Segmentation'})));
n=height(F);

%% File paths
wtPath=getPathColumn(F,{'FinalWTMap','Final_WT_Map'});
distancePath=getPathColumn(F,{'FinalDistanceMap','Final_Distance_Map'});
t1cePath=getPathColumn(F,{'T1CEFile','T1GDFile','T1gdFile'});
t1Path=getPathColumn(F,{'T1File'});
nawmPath=getPathColumn(F,{'FinalNAWMMap','Final_NAWM_Map'});

%% Parallel setup
parallelUsed=false;
if useParallel && license('test','Distrib_Computing_Toolbox')
    try
        pool=gcp('nocreate');
        if isempty(pool),parpool('local');end
        parallelUsed=true;
    catch ME
        warning('Parallel pool unavailable; continuing serially: %s',ME.message);
    end
end

%% Subject-level NIfTI extraction
coreList=cfg.CoreThresholds;deepList=cfg.DeepThresholds;
nComb=numel(coreList)*numel(deepList);
subjectRows=cell(n,1);
errorText=cell(n,1);

if parallelUsed
    parfor i=1:n
        try
            subjectRows{i}=extractSubject(subjectID{i},wtPath{i},distancePath{i}, ...
                t1cePath{i},t1Path{i},nawmPath{i},coreList,deepList);
        catch ME
            errorText{i}=sprintf('%s: %s',subjectID{i},ME.message);
        end
    end
else
    for i=1:n
        try
            subjectRows{i}=extractSubject(subjectID{i},wtPath{i},distancePath{i}, ...
                t1cePath{i},t1Path{i},nawmPath{i},coreList,deepList);
        catch ME
            errorText{i}=sprintf('%s: %s',subjectID{i},ME.message);
        end
    end
end
if any(~cellfun(@isempty,errorText))
    error('Feature extraction failed:\n%s',strjoin(errorText(~cellfun(@isempty,errorText)),'\n'));
end
R=vertcat(subjectRows{:});
R.Outcome=y;R.Age=age;R.Grade3=grade3;R.LogWTVolume=logVolume;
R.ManualSegmentation=manual;R.ScannerManufacturer=manufacturer;R.FieldStrength=fieldStrength;

%% Primary variables
primaryCore=3;primaryDeep=5;
prefix=sprintf('C%d_D%d_',primaryCore,primaryDeep);
p90Primary=R.([prefix 'T1CEP90']);
deepPrimary=R.([prefix 'P90DeepFraction']);
geometryPrimary=R.([prefix 'GeometryDeepFraction']);
enrichDiff=R.([prefix 'EnrichmentDifference']);
enrichRatio=R.([prefix 'EnrichmentRatio']);

%% 1. Threshold robustness
thresholdRows=cell(nComb,17);counter=0;
for c=coreList
    for d=deepList
        counter=counter+1;
        pre=sprintf('C%d_D%d_',c,d);
        p90=R.([pre 'T1CEP90']);
        deep=R.([pre 'P90DeepFraction']);
        geom=R.([pre 'GeometryDeepFraction']);
        enrich=R.([pre 'EnrichmentDifference']);
        [pValue,medCo,iqrCo,medNon,iqrNon]=groupSummary(y,enrich);
        q=rawAUC(y,enrich);
        perf=crossValidatedModel(y,[age logVolume p90 enrich],cfg, ...
            cfg.Seed+1000*c+10*d);
        thresholdRows(counter,:)={c,d,medCo,iqrCo(1),iqrCo(2), ...
            medNon,iqrNon(1),iqrNon(2),pValue,q, ...
            perf.AUC,perf.Brier,perf.CalibrationIntercept, ...
            perf.CalibrationSlope,median(deep(y)),median(deep(~y)), ...
            corrSpearman(deep,geom)};
    end
end
thresholdTable=cell2table(thresholdRows,'VariableNames',{ ...
    'CoreThresholdMM','DeepThresholdMM','EnrichmentMedianCodeleted', ...
    'EnrichmentQ1Codeleted','EnrichmentQ3Codeleted', ...
    'EnrichmentMedianNonCodeleted','EnrichmentQ1NonCodeleted', ...
    'EnrichmentQ3NonCodeleted','PValue','RawAUC', ...
    'AgeVolumeP90Enrichment_OOFAUC','BrierScore','CalibrationIntercept', ...
    'CalibrationSlope','DeepFractionMedianCodeleted', ...
    'DeepFractionMedianNonCodeleted','CorrelationDeepVsGeometry'});
thresholdTable.FDRQValue=bhFDR(thresholdTable.PValue);

%% 2. Geometry association and shape-adjusted models
shapeNames={'WTSphericity','WTElongation','WTBoundingBoxOccupancy', ...
    'GeometryDeepFraction'};
shapeMatrix=[R.WTSphericity R.WTElongation R.WTBoundingBoxOccupancy geometryPrimary];
geometryRows=cell(numel(shapeNames)+5,12);k=0;
for j=1:numel(shapeNames)
    k=k+1;x=shapeMatrix(:,j);
    [p,mc,ic,mn,inon]=groupSummary(y,x);
    geometryRows(k,:)={shapeNames{j},mc,ic(1),ic(2),mn,inon(1),inon(2), ...
        p,rawAUC(y,x),corrSpearman(deepPrimary,x),NaN,NaN};
end
candidateNames={'P90DeepFraction','GeometryDeepFraction', ...
    'EnrichmentDifference','EnrichmentRatio','P90DeepFraction_AdjustedForShape'};
candidateValues={deepPrimary,geometryPrimary,enrichDiff,enrichRatio,deepPrimary};
for j=1:numel(candidateNames)
    k=k+1;x=candidateValues{j};
    [p,mc,ic,mn,inon]=groupSummary(y,x);
    if j<5
        perf=crossValidatedModel(y,[age logVolume p90Primary x],cfg,cfg.Seed+2000+j);
    else
        perf=crossValidatedModel(y,[age logVolume p90Primary deepPrimary ...
            R.WTSphericity R.WTElongation R.WTBoundingBoxOccupancy], ...
            cfg,cfg.Seed+2000+j);
    end
    geometryRows(k,:)={candidateNames{j},mc,ic(1),ic(2),mn,inon(1),inon(2), ...
        p,rawAUC(y,x),corrSpearman(deepPrimary,x),perf.AUC,perf.Brier};
end
geometryTable=cell2table(geometryRows(1:k,:),'VariableNames',{ ...
    'Feature','MedianCodeleted','Q1Codeleted','Q3Codeleted', ...
    'MedianNonCodeleted','Q1NonCodeleted','Q3NonCodeleted','PValue', ...
    'RawAUC','CorrelationWithP90DeepFraction','AdjustedOOFAUC','BrierScore'});
geometryTable.FDRQValue=bhFDR(geometryTable.PValue);

%% 3. Age-adjusted and preoperative model comparisons
modelSpec={ ...
 'AgeVolume',[age logVolume]; ...
 'AgeVolume_P90',[age logVolume p90Primary]; ...
 'AgeVolume_Deep',[age logVolume deepPrimary]; ...
 'AgeVolume_P90_Deep',[age logVolume p90Primary deepPrimary]; ...
 'AgeVolume_P90_Enrichment',[age logVolume p90Primary enrichDiff]; ...
 'AgeGradeVolume',[age grade3 logVolume]; ...
 'AgeGradeVolume_P90_Deep',[age grade3 logVolume p90Primary deepPrimary]; ...
 'GradeVolume_P90_Deep',[grade3 logVolume p90Primary deepPrimary]};
modelRows=cell(size(modelSpec,1),10);
modelPred=cell(size(modelSpec,1),1);
for j=1:size(modelSpec,1)
    perf=crossValidatedModel(y,modelSpec{j,2},cfg,cfg.Seed+3000+j);
    [aucCI,brierCI]=bootstrapPerf(y,perf.MeanOOF,cfg.Bootstrap,cfg.Seed+3100+j);
    modelRows(j,:)={modelSpec{j,1},perf.AUC,aucCI(1),aucCI(2), ...
        perf.Brier,brierCI(1),brierCI(2),perf.CalibrationIntercept, ...
        perf.CalibrationSlope,size(modelSpec{j,2},2)};
    modelPred{j}=perf.MeanOOF;
end
ageModels=cell2table(modelRows,'VariableNames',{ ...
    'Model','AUC','AUC_CI_Lower','AUC_CI_Upper','BrierScore', ...
    'Brier_CI_Lower','Brier_CI_Upper','CalibrationIntercept', ...
    'CalibrationSlope','PredictorCount'});

% Paired comparisons most relevant to reviewers.
pairs={ 'AgeVolume','AgeVolume_P90',1,2; ...
        'AgeVolume_P90','AgeVolume_P90_Deep',2,4; ...
        'AgeVolume_P90','AgeVolume_P90_Enrichment',2,5; ...
        'AgeGradeVolume','AgeGradeVolume_P90_Deep',6,7};
agePairRows=cell(size(pairs,1),10);
for j=1:size(pairs,1)
    b=pairedBootstrap(y,modelPred{pairs{j,3}},modelPred{pairs{j,4}}, ...
        cfg.Bootstrap,cfg.Seed+3200+j);
    agePairRows(j,:)={pairs{j,1},pairs{j,2},b.DeltaAUC,b.AUC_CI(1), ...
        b.AUC_CI(2),b.ProbAUCPositive,b.DeltaBrier,b.Brier_CI(1), ...
        b.Brier_CI(2),b.ProbBrierNegative};
end
ageComparisons=cell2table(agePairRows,'VariableNames',{ ...
    'ReferenceModel','ComparisonModel','DeltaAUC','DeltaAUC_CI_Lower', ...
    'DeltaAUC_CI_Upper','ProbabilityDeltaAUCPositive','DeltaBrier', ...
    'DeltaBrier_CI_Lower','DeltaBrier_CI_Upper', ...
    'ProbabilityDeltaBrierNegative'});

%% 4. Scanner and segmentation sensitivity
% Manufacturer: GE, Siemens, Philips, other/not reported; use 3 indicators.
ge=strcmpi(manufacturer,'GE');siemens=strcmpi(manufacturer,'SIEMENS');
philips=strcmpi(manufacturer,'PHILIPS');
field3T=abs(fieldStrength-3)<0.05;
fieldKnown=isfinite(fieldStrength);
field15T=abs(fieldStrength-1.5)<0.05;

sensSpecs={ ...
 'Primary_AgeGradeVolume',[age grade3 logVolume p90Primary deepPrimary]; ...
 'PlusManualSegmentation',[age grade3 logVolume p90Primary deepPrimary manual]; ...
 'PlusManufacturer',[age grade3 logVolume p90Primary deepPrimary ge siemens philips]; ...
 'PlusFieldStrength3T',[age grade3 logVolume p90Primary deepPrimary field3T fieldKnown]; ...
 'Restricted_1p5T_or_3T',[age grade3 logVolume p90Primary deepPrimary]};
sensRows=cell(size(sensSpecs,1),8);
for j=1:size(sensSpecs,1)
    if strcmp(sensSpecs{j,1},'Restricted_1p5T_or_3T')
        use=field15T|field3T;
    else
        use=true(n,1);
    end
    perf=crossValidatedModel(y(use),sensSpecs{j,2}(use,:),cfg,cfg.Seed+4000+j);
    sensRows(j,:)={sensSpecs{j,1},nnz(use),perf.AUC,perf.Brier, ...
        perf.CalibrationIntercept,perf.CalibrationSlope, ...
        nnz(y(use)),nnz(~y(use))};
end
scannerSensitivity=cell2table(sensRows,'VariableNames',{ ...
    'Analysis','N','AUC','BrierScore','CalibrationIntercept', ...
    'CalibrationSlope','NCodeleted','NNonCodeleted'});

%% 5. Precontrast-T1 analyses
preNames={'Core3T1P90','T1AtT1CEP90Median','T1CEAtP90Median', ...
    'PostMinusPreAtP90Median','PostToPreRatioAtP90Median'};
preValues=[R.Core3T1P90 R.T1AtT1CEP90Median R.T1CEAtP90Median ...
    R.PostMinusPreAtP90Median R.PostToPreRatioAtP90Median];
preRows=cell(numel(preNames),13);
for j=1:numel(preNames)
    x=preValues(:,j);[p,mc,ic,mn,inon]=groupSummary(y,x);
    perf=crossValidatedModel(y,[age logVolume x],cfg,cfg.Seed+5000+j);
    preRows(j,:)={preNames{j},mc,ic(1),ic(2),mn,inon(1),inon(2), ...
        p,rawAUC(y,x),perf.AUC,perf.Brier,perf.CalibrationIntercept, ...
        perf.CalibrationSlope};
end
precontrastTable=cell2table(preRows,'VariableNames',{ ...
    'Feature','MedianCodeleted','Q1Codeleted','Q3Codeleted', ...
    'MedianNonCodeleted','Q1NonCodeleted','Q3NonCodeleted','PValue', ...
    'RawAUC','AgeVolumeAdjustedOOFAUC','BrierScore', ...
    'CalibrationIntercept','CalibrationSlope'});
precontrastTable.FDRQValue=bhFDR(precontrastTable.PValue);

% Does postcontrast P90 retain information after precontrast P90?
postPreSpecs={ ...
 'AgeVolume_T1P90',[age logVolume R.Core3T1P90]; ...
 'AgeVolume_T1CEP90',[age logVolume p90Primary]; ...
 'AgeVolume_T1P90_T1CEP90',[age logVolume R.Core3T1P90 p90Primary]; ...
 'AgeVolume_T1P90_T1CEP90_Deep',[age logVolume R.Core3T1P90 p90Primary deepPrimary]};
postPreRows=cell(size(postPreSpecs,1),6);
for j=1:size(postPreSpecs,1)
    perf=crossValidatedModel(y,postPreSpecs{j,2},cfg,cfg.Seed+5100+j);
    postPreRows(j,:)={postPreSpecs{j,1},perf.AUC,perf.Brier, ...
        perf.CalibrationIntercept,perf.CalibrationSlope, ...
        size(postPreSpecs{j,2},2)};
end
postPreModels=cell2table(postPreRows,'VariableNames',{ ...
    'Model','AUC','BrierScore','CalibrationIntercept', ...
    'CalibrationSlope','PredictorCount'});

%% 6. Audit of spatial feature counts
allTailNumeric={};
for j=1:width(T)
    if isnumeric(T.(T.Properties.VariableNames{j})) || ...
            islogical(T.(T.Properties.VariableNames{j}))
        allTailNumeric{end+1,1}=T.Properties.VariableNames{j}; %#ok<AGROW>
    end
end
excludedDefinition={'P90FractionCore3mm';'P95FractionCore3mm'; ...
    'P90Core2OverlapFraction';'P95Core2OverlapFraction'; ...
    'P95WithinP90Fraction'};
excludedNonSpatial={'Outcome';'Grade';'WTVolumeML';'LogWTVolume'; ...
    'Core3mmVoxelCount';'Core3mmVolumeML';'Core3mmT1CEP90';'Core3mmT1CEP95'};
auditNames=[allTailNumeric;excludedDefinition;excludedNonSpatial];
auditClass=[repmat({'NumericColumnInSource'},numel(allTailNumeric),1); ...
    repmat({'DefinitionConstrained'},numel(excludedDefinition),1); ...
    repmat({'NonSpatialOrAnchor'},numel(excludedNonSpatial),1)];
featureCountAudit=table(auditNames,auditClass,'VariableNames',{'Feature','Classification'});

%% Config and write output
config=table( ...
    {'RandomSeed';'OuterFolds';'OuterRepeats';'BootstrapReplicates'; ...
     'CoreThresholdsMM';'DeepThresholdsMM';'ParallelUsed';'ParallelNiftiIO'}, ...
    {num2str(cfg.Seed);num2str(cfg.OuterFolds);num2str(cfg.OuterRepeats); ...
     num2str(cfg.Bootstrap);mat2str(cfg.CoreThresholds); ...
     mat2str(cfg.DeepThresholds);mat2str(parallelUsed); ...
     'Manual worker-local decompression for .nii.gz'}, ...
    'VariableNames',{'Item','Value'});

if exist(outputWorkbook,'file')
    try,delete(outputWorkbook);catch,error('Close output workbook and rerun.');end
end
writetable(config,outputWorkbook,'Sheet','00_Config');
writetable(R,outputWorkbook,'Sheet','01_SubjectFeatures');
writetable(thresholdTable,outputWorkbook,'Sheet','02_ThresholdSensitivity');
writetable(geometryTable,outputWorkbook,'Sheet','03_Geometry');
writetable(ageModels,outputWorkbook,'Sheet','04_AgeAdjustedModels');
writetable(ageComparisons,outputWorkbook,'Sheet','05_AgeModelComparisons');
writetable(scannerSensitivity,outputWorkbook,'Sheet','06_ScannerSegSensitivity');
writetable(precontrastTable,outputWorkbook,'Sheet','07_PrecontrastFeatures');
writetable(postPreModels,outputWorkbook,'Sheet','08_PostPreModels');
writetable(featureCountAudit,outputWorkbook,'Sheet','09_FeatureCountAudit');

% Optionally run nested CV in the same batch.
nestedOutput='';
if exist('run_utsw_nested_cross_validation','file')==2
    nestedOutput=strrep(outputWorkbook,'.xlsx','_NestedCV.xlsx');
    run_utsw_nested_cross_validation(finalCohortWorkbook, ...
        histogramWorkbook,tailWorkbook,nestedOutput);
else
    warning(['run_utsw_nested_cross_validation.m was not found on the ' ...
        'MATLAB path; sensitivity analyses completed without nested CV.']);
end

results=struct('OutputWorkbook',outputWorkbook,'NestedWorkbook',nestedOutput, ...
    'ThresholdSensitivity',thresholdTable,'Geometry',geometryTable, ...
    'AgeAdjustedModels',ageModels,'ScannerSensitivity',scannerSensitivity, ...
    'Precontrast',precontrastTable);
fprintf('\nRevision analyses completed.\n%s\n',outputWorkbook);
end

%% Subject extraction
function R=extractSubject(id,wtPath,dPath,t1cePath,t1Path,nawmPath,cores,deeps)
for p={wtPath,dPath,t1cePath,t1Path,nawmPath}
    if ~exist(p{1},'file'),error('Missing file: %s',p{1});end
end
% MATLAB R2019a may emit repeated cleanup warnings when multiple PARFOR
% workers call NIFTIREAD directly on the same .nii.gz files. Each subject
% therefore receives a worker-local temporary directory, compressed NIfTI
% files are manually expanded there, and NIFTIREAD only sees .nii files.
localDir=tempname(tempdir);
[ok,msg]=mkdir(localDir);
if ~ok,error('Could not create worker-local temporary directory: %s',msg);end
cleanupLocal=onCleanup(@()safeRemoveDirectory(localDir)); %#ok<NASGU>
WT=safeNiftiRead(wtPath,localDir)>0;
D=double(safeNiftiRead(dPath,localDir));
T1CE=double(safeNiftiRead(t1cePath,localDir));
T1=double(safeNiftiRead(t1Path,localDir));
NAWM=safeNiftiRead(nawmPath,localDir)>0;
assert(isequal(size(WT),size(D),size(T1CE),size(T1),size(NAWM)), ...
    'Geometry mismatch.');
validCE=NAWM&isfinite(T1CE)&T1CE>0;validT1=NAWM&isfinite(T1)&T1>0;
if nnz(validCE)<1000||nnz(validT1)<1000,error('Insufficient NAWM voxels.');end
T1CEn=T1CE/median(T1CE(validCE));T1n=T1/median(T1(validT1));

% Shape geometry in 1-mm isotropic space.
volume=nnz(WT);surface=exposedSurfaceArea(WT);
sphericity=pi^(1/3)*(6*volume)^(2/3)/max(surface,eps);
[r,c,z]=ind2sub(size(WT),find(WT));coords=[r c z];e=eig(cov(coords));e=sort(max(e,eps),'descend');
elongation=sqrt(e(1)/e(3));
bb=(max(r)-min(r)+1)*(max(c)-min(c)+1)*(max(z)-min(z)+1);
occupancy=volume/bb;

names={'SubjectID','WTSphericity','WTElongation','WTBoundingBoxOccupancy', ...
    'Core3T1P90','T1AtT1CEP90Median','T1CEAtP90Median', ...
    'PostMinusPreAtP90Median','PostToPreRatioAtP90Median'};
values={id,sphericity,elongation,occupancy,NaN,NaN,NaN,NaN,NaN};
for core=cores
    C=WT&D>core&isfinite(T1CEn);
    if nnz(C)<10,error('Insufficient Core%d voxels.',core);end
    p90=percentileLocal(T1CEn(C),90);tail=C&T1CEn>=p90;
    if core==3
        t1p90=percentileLocal(T1n(C&isfinite(T1n)),90);
        preMed=median(T1n(tail&isfinite(T1n)));
        postMed=median(T1CEn(tail));
        values(5:9)={t1p90,preMed,postMed,postMed-preMed,postMed/max(preMed,eps)};
    end
    for deep=deeps
        geom=nnz(C&D>deep)/nnz(C);
        tailDeep=nnz(tail&D>deep)/nnz(tail);
        diff=tailDeep-geom;ratio=tailDeep/max(geom,eps);
        pre=sprintf('C%d_D%d_',core,deep);
        names=[names,{[pre 'T1CEP90'],[pre 'P90DeepFraction'], ...
            [pre 'GeometryDeepFraction'],[pre 'EnrichmentDifference'], ...
            [pre 'EnrichmentRatio']}]; %#ok<AGROW>
        values=[values,{p90,tailDeep,geom,diff,ratio}]; %#ok<AGROW>
    end
end
R=cell2table(values,'VariableNames',names);
end

function area=exposedSurfaceArea(B)
B=logical(B);P=false(size(B)+2);P(2:end-1,2:end-1,2:end-1)=B;
area=nnz(P(2:end-1,2:end-1,2:end-1)&~P(1:end-2,2:end-1,2:end-1))+ ...
 nnz(P(2:end-1,2:end-1,2:end-1)&~P(3:end,2:end-1,2:end-1))+ ...
 nnz(P(2:end-1,2:end-1,2:end-1)&~P(2:end-1,1:end-2,2:end-1))+ ...
 nnz(P(2:end-1,2:end-1,2:end-1)&~P(2:end-1,3:end,2:end-1))+ ...
 nnz(P(2:end-1,2:end-1,2:end-1)&~P(2:end-1,2:end-1,1:end-2))+ ...
 nnz(P(2:end-1,2:end-1,2:end-1)&~P(2:end-1,2:end-1,3:end));
end

%% Parallel-safe NIfTI input
function volume=safeNiftiRead(sourcePath,localDir)
% SAFENIFTIREAD prevents MATLAB R2019a NIFTI temporary-file collisions.
% For .nii.gz, the compressed file is copied to a unique worker-local name,
% manually decompressed, and the resulting .nii is read. For .nii, the file
% is read directly because no internal temporary extraction is required.
sourcePath=char(sourcePath);
if ~exist(sourcePath,'file')
    error('NIfTI source does not exist or is inaccessible: %s',sourcePath);
end
lowerPath=lower(sourcePath);
if length(lowerPath)>=7 && strcmp(lowerPath(end-6:end),'.nii.gz')
    [~,baseName,~]=fileparts(sourcePath); % baseName still ends in .nii
    uniqueToken=sprintf('%s_%d_%d',char(java.util.UUID.randomUUID), ...
        featurePidSafe(),randi(2^31-1));
    localGz=fullfile(localDir,[uniqueToken '.nii.gz']);
    [copied,msg]=copyfile(sourcePath,localGz,'f');
    if ~copied
        error('Could not copy compressed NIfTI to worker-local storage: %s',msg);
    end
    try
        outputs=gunzip(localGz,localDir);
    catch ME
        error('Could not decompress %s locally: %s',sourcePath,ME.message);
    end
    if isempty(outputs)||~exist(outputs{1},'file')
        error('Local decompression produced no readable NIfTI for %s.',sourcePath);
    end
    volume=niftiread(outputs{1});
elseif length(lowerPath)>=4 && strcmp(lowerPath(end-3:end),'.nii')
    volume=niftiread(sourcePath);
else
    error('Unsupported NIfTI extension. Expected .nii or .nii.gz: %s',sourcePath);
end
end

function pid=featurePidSafe()
% FEATURE('getpid') is available in supported desktop MATLAB releases, but
% use a fallback so the helper remains safe on workers and older releases.
try
    pid=feature('getpid');
catch
    pid=0;
end
end

function safeRemoveDirectory(folderPath)
% Cleanup must never interrupt analysis or emit repetitive access warnings.
if exist(folderPath,'dir')
    try
        rmdir(folderPath,'s');
    catch
        % Ignore cleanup failure. The operating system can remove residual
        % worker-local temporary files after the MATLAB session ends.
    end
end
end

%% Repeated CV models
function perf=crossValidatedModel(y,X,cfg,seed)
if any(~isfinite(X(:))),error('Model matrix contains non-finite values.');end
n=numel(y);P=nan(n,cfg.OuterRepeats);
for rep=1:cfg.OuterRepeats
    folds=makeStratifiedFolds(y,cfg.OuterFolds,seed+rep);
    for f=1:cfg.OuterFolds
        te=folds==f;tr=~te;[Ztr,Zte]=standardizeMatrix(X(tr,:),X(te,:));
        beta=fitIRLS([ones(nnz(tr),1) Ztr],y(tr),cfg);
        P(te,rep)=sigmoid([ones(nnz(te),1) Zte]*beta);
    end
end
meanP=mean(P,2);[ci,sl]=calibrationLocal(y,meanP,cfg);
perf=struct('MeanOOF',meanP,'AUC',rawAUC(y,meanP), ...
    'Brier',mean((double(y)-meanP).^2),'CalibrationIntercept',ci, ...
    'CalibrationSlope',sl);
end

function [Atr,Ate]=standardizeMatrix(Atr,Ate)
mu=mean(Atr,1);sd=std(Atr,0,1);sd(~isfinite(sd)|sd<1e-12)=1;
Atr=(Atr-mu)./sd;Ate=(Ate-mu)./sd;
end
function beta=fitIRLS(X,y,cfg)
beta=zeros(size(X,2),1);y=double(y(:));
for it=1:cfg.MaxIRLSIterations
 p=sigmoid(X*beta);w=max(p.*(1-p),1e-8);z=X*beta+(y-p)./w;
 b=(X'*(X.*w)+cfg.RidgeEpsilon*eye(size(X,2)))\(X'*(w.*z));
 if max(abs(b-beta))<cfg.IRLSTolerance,beta=b;return;end;beta=b;
end
end
function p=sigmoid(z),z=max(min(z,35),-35);p=1./(1+exp(-z));end
function folds=makeStratifiedFolds(y,k,seed)
rng(seed,'twister');folds=zeros(numel(y),1);
for v=[false true],idx=find(y==v);idx=idx(randperm(numel(idx)));folds(idx)=mod((0:numel(idx)-1)',k)+1;end
end

%% Statistics
function [p,mc,ic,mn,inon]=groupSummary(y,x)
a=x(y);b=x(~y);mc=median(a);mn=median(b);ic=[percentileLocal(a,25) percentileLocal(a,75)];inon=[percentileLocal(b,25) percentileLocal(b,75)];p=mannWhitneyP(a,b);
end
function p=mannWhitneyP(a,b)
% MANNWHITNEYP Two-sided Mann-Whitney U test with tie correction.
% This implementation avoids categorical/histcounts because MATLAB R2019a
% can fail when automatically creating category names from arbitrary
% floating-point feature values.
a=a(isfinite(a));
b=b(isfinite(b));
a=a(:); b=b(:);
n1=numel(a); n2=numel(b);
if n1==0 || n2==0
    p=NaN;
    return;
end
x=[a;b];
r=averageRanks(x);
U=sum(r(1:n1))-n1*(n1+1)/2;
mu=n1*n2/2;
N=n1+n2;

% Tie-group sizes are obtained numerically, without categorical labels.
[sortedX,~]=sort(x);
if N==1
    tieCounts=1;
else
    groupStart=[true; diff(sortedX)~=0];
    startIndex=find(groupStart);
    endIndex=[startIndex(2:end)-1; N];
    tieCounts=endIndex-startIndex+1;
end
tieCorrection=sum(tieCounts.^3-tieCounts);
varianceU=n1*n2/12*((N+1)-tieCorrection/(N*(N-1)));
if ~isfinite(varianceU) || varianceU<=0
    % All observations are identical, so there is no group separation.
    p=1;
    return;
end
z=(U-mu)/sqrt(varianceU);
p=erfc(abs(z)/sqrt(2));
p=min(max(p,0),1);
end
function auc=rawAUC(y,s)
a=s(y);b=s(~y);r=averageRanks([a;b]);n1=numel(a);n2=numel(b);auc=(sum(r(1:n1))-n1*(n1+1)/2)/(n1*n2);
end
function r=averageRanks(x)
[s,o]=sort(x);r=zeros(size(x));i=1;while i<=numel(x),j=i;while j<numel(x)&&s(j+1)==s(i),j=j+1;end;r(o(i:j))=(i+j)/2;i=j+1;end
end
function rho=corrSpearman(a,b),rho=corr(averageRanks(a),averageRanks(b),'Rows','complete');end
function q=bhFDR(p)
[sp,ord]=sort(p);m=numel(p);adj=sp.*m./(1:m)';adj=flipud(cummin(flipud(adj)));adj=min(adj,1);q=nan(size(p));q(ord)=adj;
end
function [aucCI,brierCI]=bootstrapPerf(y,p,B,seed)
rng(seed,'twister');pos=find(y);neg=find(~y);a=nan(B,1);b=nan(B,1);
for i=1:B,idx=[pos(randi(numel(pos),numel(pos),1));neg(randi(numel(neg),numel(neg),1))];a(i)=rawAUC(y(idx),p(idx));b(i)=mean((double(y(idx))-p(idx)).^2);end
aucCI=[percentileLocal(a,2.5) percentileLocal(a,97.5)];brierCI=[percentileLocal(b,2.5) percentileLocal(b,97.5)];
end
function out=pairedBootstrap(y,a,b,B,seed)
rng(seed,'twister');pos=find(y);neg=find(~y);da=nan(B,1);db=nan(B,1);
for i=1:B,idx=[pos(randi(numel(pos),numel(pos),1));neg(randi(numel(neg),numel(neg),1))];da(i)=rawAUC(y(idx),b(idx))-rawAUC(y(idx),a(idx));db(i)=mean((double(y(idx))-b(idx)).^2)-mean((double(y(idx))-a(idx)).^2);end
out=struct('DeltaAUC',rawAUC(y,b)-rawAUC(y,a),'AUC_CI',[percentileLocal(da,2.5) percentileLocal(da,97.5)],'ProbAUCPositive',mean(da>0),'DeltaBrier',mean((double(y)-b).^2)-mean((double(y)-a).^2),'Brier_CI',[percentileLocal(db,2.5) percentileLocal(db,97.5)],'ProbBrierNegative',mean(db<0));
end
function [i,s]=calibrationLocal(y,p,cfg),p=min(max(p,1e-6),1-1e-6);b=fitIRLS([ones(numel(y),1) log(p./(1-p))],y,cfg);i=b(1);s=b(2);end

%% Utilities
function paths=getPathColumn(T,candidates),name=findVariable(T,candidates);paths=toCellText(T.(name));end
function sheet=chooseSheet(path,candidates),[~,s]=xlsfinfo(path);for i=1:numel(candidates),if any(strcmp(s,candidates{i})),sheet=candidates{i};return;end,end;error('Sheet not found.');end
function name=findVariable(T,candidates)
vars=T.Properties.VariableNames;for i=1:numel(candidates),v=matlab.lang.makeValidName(candidates{i});j=find(strcmpi(vars,candidates{i})|strcmpi(vars,v),1);if ~isempty(j),name=vars{j};return;end,end;error('Variable not found: %s',strjoin(candidates,' | '));
end
function out=normalizeOutcome(v),t=lowerCellText(v);out=strcmp(t,'co-deleted')|strcmp(t,'codeleted')|strcmp(t,'true')|strcmp(t,'1');end
function out=normalizeYesNo(v),t=lowerCellText(v);out=double(strcmp(t,'yes')|strcmp(t,'y')|strcmp(t,'true')|strcmp(t,'1'));end
function out=normalizeText(v),out=upperCellText(v);for i=1:numel(out),if isempty(out{i}),out{i}='UNKNOWN';end,end
end
function x=numericColumn(v),if isnumeric(v),x=double(v);else,t=toCellText(v);x=cellfun(@str2double,t);end;x=x(:);end
function t=toCellText(v)
if iscell(v),t=cell(size(v));for i=1:numel(v),if ischar(v{i}),t{i}=v{i};elseif isstring(v{i}),t{i}=char(v{i});elseif isnumeric(v{i})&&isscalar(v{i}),t{i}=num2str(v{i});else,t{i}='';end,end
elseif isstring(v)||iscategorical(v),t=cellstr(v);elseif ischar(v),t=cellstr(v);elseif isnumeric(v),t=arrayfun(@num2str,v,'UniformOutput',false);else,t=cellstr(string(v));end;t=t(:);
end
function t=upperCellText(v),t=toCellText(v);for i=1:numel(t),t{i}=upper(strtrim(t{i}));end,end
function t=lowerCellText(v),t=toCellText(v);for i=1:numel(t),t{i}=lower(strtrim(t{i}));end,end
function q=percentileLocal(x,p),x=sort(x(isfinite(x)));pos=1+(numel(x)-1)*p/100;lo=floor(pos);hi=ceil(pos);if lo==hi,q=x(lo);else,q=x(lo)+(pos-lo)*(x(hi)-x(lo));end
end
