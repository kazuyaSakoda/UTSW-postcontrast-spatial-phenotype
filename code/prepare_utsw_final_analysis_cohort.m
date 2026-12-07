function [finalManifest, wtFeatures, coreFeatures, excludedCases] = ...
    prepare_utsw_final_analysis_cohort(auditWorkbook, mismatchWorkbook, ...
    visualQCWorkbook, outputRoot)
% PREPARE_UTSW_FINAL_ANALYSIS_COHORT
% MATLAB R2019a-compatible final cohort preparation and recalculation.
%
% This script freezes the visual-QC decisions, selects the final WT and
% NAWM source for every subject, and recalculates mismatch maps and fixed
% core features for the final included cohort.
%
% Final decisions encoded in this version
%   EXCLUDE:
%       BT0694, BT0848
%
%   INCLUDE using CLEANED WT and CLEANED NAWM:
%       BT0181, BT0269, BT0315, BT0533, BT0712, BT0812
%
%   INCLUDE using ORIGINAL WT and CLEANED NAWM:
%       BT0188, BT0310, BT0709, BT0802, BT0950,
%       BT1054, BT1140, BT1209, BT1288
%
%   All other included subjects:
%       ORIGINAL WT and PIPELINE_RECOMPUTED NAWM
%
% Outputs
%   PATH_TO_OUTPUT_DIRECTORY\UTSW_FinalCohort.xlsx
%   PATH_TO_OUTPUT_DIRECTORY\FinalAnalysisMaps\BTxxxx\
%       final_mismatch_logratio.nii.gz
%       final_t2_flair_difference.nii.gz
%       final_boundary_distance_mm.nii.gz
%       final_wt_mask.nii.gz
%       final_nawm_mask.nii.gz
%
% Run
%   prepare_utsw_final_analysis_cohort
%
% Notes
%   - Source MRI and source segmentation files are never overwritten.
%   - Every included subject is recalculated, ensuring one consistent final
%     normalization and feature-extraction implementation.
%   - The resulting 02_FinalManifest sheet should be used as the only input
%     manifest for subsequent habitat analysis.

%% Default paths and settings
if nargin < 1 || isempty(auditWorkbook)
    auditWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_DataAudit.xlsx';
end
if nargin < 2 || isempty(mismatchWorkbook)
    mismatchWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_MismatchAnalysis.xlsx';
end
if nargin < 3 || isempty(visualQCWorkbook)
    visualQCWorkbook = 'PATH_TO_OUTPUT_DIRECTORY\UTSW_VisualQC.xlsx';
end
if nargin < 4 || isempty(outputRoot)
    outputRoot = 'PATH_TO_OUTPUT_DIRECTORY';
end

auditWorkbook = char(auditWorkbook);
mismatchWorkbook = char(mismatchWorkbook);
visualQCWorkbook = char(visualQCWorkbook);
outputRoot = char(outputRoot);
outputWorkbook = fullfile(outputRoot,'UTSW_FinalCohort.xlsx');
finalMapRoot = fullfile(outputRoot,'FinalAnalysisMaps');
versionText = '1.0.0';
runTime = datestr(now,31);

wmProbabilityThreshold = 0.90;
wmExclusionDistanceMM = 10.0;
minimumSequenceSpecificWMVoxels = 1000;
coreDistancesMM = [1 2 3];
epsilonValue = 1e-6;
saveFinalMaps = true;

excludeIDs = {'BT0694','BT0848'};
cleanedWTIDs = {'BT0181','BT0269','BT0315','BT0533','BT0712','BT0812'};
originalWTCleanedNAWMIDs = {'BT0188','BT0310','BT0709','BT0802', ...
    'BT0950','BT1054','BT1140','BT1209','BT1288'};

excludeReasons = { ...
    'Whole-tumor segmentation remains anatomically implausible after cleaning', ...
    'Unusable or corrupted T2 and FLAIR image content'};

requiredFiles = {auditWorkbook,mismatchWorkbook,visualQCWorkbook};
for i=1:numel(requiredFiles)
    if ~exist(requiredFiles{i},'file')
        error('Required workbook was not found:\n%s',requiredFiles{i});
    end
end
if ~exist(outputRoot,'dir'),mkdir(outputRoot);end
if ~exist(finalMapRoot,'dir'),mkdir(finalMapRoot);end
if exist('bwdist','file')~=2 || exist('bwconncomp','file')~=2
    error('Image Processing Toolbox is required.');
end

fprintf('============================================================\n');
fprintf('UTSW final cohort preparation v%s\n',versionText);
fprintf('Audit workbook   : %s\n',auditWorkbook);
fprintf('Mismatch workbook: %s\n',mismatchWorkbook);
fprintf('Visual QC        : %s\n',visualQCWorkbook);
fprintf('Output workbook  : %s\n',outputWorkbook);
fprintf('============================================================\n\n');

%% Read source tables
A = readtable(auditWorkbook,'Sheet','03_AnalysisReady');
Q = readtable(mismatchWorkbook,'Sheet','02_SubjectQC');
V = readtable(visualQCWorkbook,'Sheet','02_VisualReview');

requiredA = {'SubjectID','TumorGrade','Codel1p19q','T1File','T1CEFile', ...
    'T2File','FLAIRFile','SegmentationFile'};
requiredQ = {'SubjectID','C2File'};
requiredV = {'SubjectID','ReviewDecision','QCReason'};
assertVariables(A,requiredA,'03_AnalysisReady');
assertVariables(Q,requiredQ,'02_SubjectQC');
assertVariables(V,requiredV,'02_VisualReview');

SubjectID = upperCellText(A.SubjectID);
TumorGrade = double(A.TumorGrade);
Codel1p19q = toCellText(A.Codel1p19q);
T1File = toCellText(A.T1File);
T1CEFile = toCellText(A.T1CEFile);
T2File = toCellText(A.T2File);
FLAIRFile = toCellText(A.FLAIRFile);
SegmentationFile = toCellText(A.SegmentationFile);
n = height(A);

[qFound,qRow] = ismember(SubjectID,upperCellText(Q.SubjectID));
[vFound,vRow] = ismember(SubjectID,upperCellText(V.SubjectID));
if ~all(qFound),error('Some subjects were not found in mismatch SubjectQC.');end
if ~all(vFound),error('Some subjects were not found in visual QC.');end
Q = Q(qRow,:);
V = V(vRow,:);
C2File = toCellText(Q.C2File);
PreviousReviewDecision = toCellText(V.ReviewDecision);
PreviousQCReason = toCellText(V.QCReason);

%% Build final decisions and mask-source paths
FinalDecision = repmat({'INCLUDE'},n,1);
ExclusionReason = cell(n,1);
WTSource = repmat({'ORIGINAL'},n,1);
NAWMSource = repmat({'PIPELINE_RECOMPUTED'},n,1);
WTMaskPath = cell(n,1);
NAWMMaskPath = cell(n,1);
NeedsFinalRecalculation = true(n,1);
QCDecisionBasis = repmat({'Visual QC passed; standard source masks'},n,1);

for i=1:n
    sid=SubjectID{i};
    WTMaskPath{i}=SegmentationFile{i};
    NAWMMaskPath{i}='RECOMPUTE_FROM_C2_AND_SOURCE_MRI';

    k=find(strcmp(excludeIDs,sid),1);
    if ~isempty(k)
        FinalDecision{i}='EXCLUDE';
        ExclusionReason{i}=excludeReasons{k};
        WTSource{i}='NOT_USED';
        NAWMSource{i}='NOT_USED';
        WTMaskPath{i}='';
        NAWMMaskPath{i}='';
        NeedsFinalRecalculation(i)=false;
        QCDecisionBasis{i}='Final manual visual-QC exclusion';
        continue;
    end

    if any(strcmp(cleanedWTIDs,sid))
        WTSource{i}='CLEANED';
        NAWMSource{i}='CLEANED';
        WTMaskPath{i}=fullfile(outputRoot,'UTSW_VisualQC_Cleaning',sid, ...
            'wt_cleaned_binary.nii.gz');
        NAWMMaskPath{i}=fullfile(outputRoot,'UTSW_VisualQC_Cleaning',sid, ...
            'nawm_cleaned_binary.nii.gz');
        QCDecisionBasis{i}='Manual QC accepted cleaned WT and cleaned NAWM';
    elseif any(strcmp(originalWTCleanedNAWMIDs,sid))
        WTSource{i}='ORIGINAL';
        NAWMSource{i}='CLEANED';
        WTMaskPath{i}=SegmentationFile{i};
        NAWMMaskPath{i}=fullfile(outputRoot,'UTSW_VisualQC_Cleaning',sid, ...
            'nawm_cleaned_binary.nii.gz');
        QCDecisionBasis{i}='Manual QC retained original WT and accepted cleaned NAWM';
    end
end

Included = strcmp(FinalDecision,'INCLUDE');
Excluded = strcmp(FinalDecision,'EXCLUDE');

% Verify all explicit cleaned masks before processing.
for i=1:n
    if Included(i) && strcmp(WTSource{i},'CLEANED') && ~exist(WTMaskPath{i},'file')
        error('Cleaned WT was not found for %s:\n%s',SubjectID{i},WTMaskPath{i});
    end
    if Included(i) && strcmp(NAWMSource{i},'CLEANED') && ~exist(NAWMMaskPath{i},'file')
        error('Cleaned NAWM was not found for %s:\n%s',SubjectID{i},NAWMMaskPath{i});
    end
end

%% Allocate final processing outputs
ProcessingStatus = repmat({'NOT_RUN'},n,1);
ProcessingError = cell(n,1);
GeometryMatch = false(n,1);
WTVoxelCount = nan(n,1);
WTVolumeML = nan(n,1);
NAWMVoxelCount = nan(n,1);
NAWMVolumeML = nan(n,1);
ValidWMVoxelCountT1 = nan(n,1);
ValidWMVoxelCountT1CE = nan(n,1);
ValidWMVoxelCountT2 = nan(n,1);
ValidWMVoxelCountFLAIR = nan(n,1);
WMMedianT1 = nan(n,1);
WMMedianT1CE = nan(n,1);
WMMedianT2 = nan(n,1);
WMMedianFLAIR = nan(n,1);
NormalizedWMMedianT1 = nan(n,1);
NormalizedWMMedianT1CE = nan(n,1);
NormalizedWMMedianT2 = nan(n,1);
NormalizedWMMedianFLAIR = nan(n,1);
NaNCountLogRatio = nan(n,1);
InfCountLogRatio = nan(n,1);
NaNCountDifference = nan(n,1);
InfCountDifference = nan(n,1);
FinalMapFolder = cell(n,1);
FinalMismatchMap = cell(n,1);
FinalDifferenceMap = cell(n,1);
FinalDistanceMap = cell(n,1);
FinalWTMap = cell(n,1);
FinalNAWMMap = cell(n,1);

featureNames = {'PositiveMismatchRatio','MeanMismatchStrength', ...
    'MismatchStd','PositiveMismatchMean','LargestMismatchClusterRatio', ...
    'DifferenceMean','DifferenceStd','DifferenceMedian','LogRatioMedian', ...
    'LogRatioIQR','VoxelCount','VolumeML'};
FWT = nan(n,numel(featureNames));
FCore = nan(n,numel(featureNames),numel(coreDistancesMM));

%% Recalculate every included subject
for s=1:n
    sid=SubjectID{s};
    if ~Included(s)
        ProcessingStatus{s}='EXCLUDED';
        continue;
    end
    fprintf('[%3d/%3d] %s | WT=%s | NAWM=%s\n', ...
        s,n,sid,WTSource{s},NAWMSource{s});
    try
        sourcePaths={T1File{s},T1CEFile{s},T2File{s},FLAIRFile{s}, ...
            SegmentationFile{s},C2File{s}};
        for k=1:numel(sourcePaths)
            if ~exist(sourcePaths{k},'file')
                error('Required source file was not found: %s',sourcePaths{k});
            end
        end

        infoT1=niftiinfo(T1File{s});
        infoT1CE=niftiinfo(T1CEFile{s});
        infoT2=niftiinfo(T2File{s});
        infoFLAIR=niftiinfo(FLAIRFile{s});
        infoSeg=niftiinfo(SegmentationFile{s});
        infoC2=niftiinfo(C2File{s});
        GeometryMatch(s)=allGeometryMatches({infoT1,infoT1CE,infoT2, ...
            infoFLAIR,infoSeg,infoC2});
        if ~GeometryMatch(s),error('Source geometry mismatch.');end

        T1=double(niftiread(T1File{s}));
        T1CE=double(niftiread(T1CEFile{s}));
        T2=double(niftiread(T2File{s}));
        FLAIR=double(niftiread(FLAIRFile{s}));
        SEG=double(niftiread(SegmentationFile{s}));
        C2=double(niftiread(C2File{s}));

        if strcmp(WTSource{s},'CLEANED')
            wt=niftiread(WTMaskPath{s})>0;
        else
            wt=isfinite(SEG)&SEG>0;
        end
        if ~isequal(size(wt),size(T2)),error('Final WT size mismatch.');end
        if ~any(wt(:)),error('Final WT is empty.');end

        vox=double(infoT1.PixelDimensions(1:3));
        voxelVolumeMM3=prod(vox);
        distanceScaleMM=mean(vox);
        WTVoxelCount(s)=nnz(wt);
        WTVolumeML(s)=WTVoxelCount(s)*voxelVolumeMM3/1000;

        if strcmp(NAWMSource{s},'CLEANED')
            nawm=niftiread(NAWMMaskPath{s})>0;
            if ~isequal(size(nawm),size(T2)),error('Cleaned NAWM size mismatch.');end
        else
            outsideDistanceMM=bwdist(wt)*distanceScaleMM;
            nawm=isfinite(C2)&C2>=wmProbabilityThreshold & ...
                outsideDistanceMM>wmExclusionDistanceMM;
        end
        NAWMVoxelCount(s)=nnz(nawm);
        NAWMVolumeML(s)=NAWMVoxelCount(s)*voxelVolumeMM3/1000;

        wmT1=nawm&isfinite(T1)&T1>0;
        wmT1CE=nawm&isfinite(T1CE)&T1CE>0;
        wmT2=nawm&isfinite(T2)&T2>0;
        wmFLAIR=nawm&isfinite(FLAIR)&FLAIR>0;
        counts=[nnz(wmT1),nnz(wmT1CE),nnz(wmT2),nnz(wmFLAIR)];
        ValidWMVoxelCountT1(s)=counts(1);
        ValidWMVoxelCountT1CE(s)=counts(2);
        ValidWMVoxelCountT2(s)=counts(3);
        ValidWMVoxelCountFLAIR(s)=counts(4);
        if any(counts<minimumSequenceSpecificWMVoxels)
            error(['Insufficient final NAWM voxels: T1=%d, T1CE=%d, ' ...
                'T2=%d, FLAIR=%d.'],counts(1),counts(2),counts(3),counts(4));
        end

        medians=[median(T1(wmT1)),median(T1CE(wmT1CE)), ...
            median(T2(wmT2)),median(FLAIR(wmFLAIR))];
        if any(~isfinite(medians))||any(medians<=0)
            error('Invalid final NAWM median.');
        end
        WMMedianT1(s)=medians(1);WMMedianT1CE(s)=medians(2);
        WMMedianT2(s)=medians(3);WMMedianFLAIR(s)=medians(4);

        nT1=T1/medians(1);nT1CE=T1CE/medians(2);
        nT2=T2/medians(3);nFLAIR=FLAIR/medians(4);
        NormalizedWMMedianT1(s)=median(nT1(wmT1));
        NormalizedWMMedianT1CE(s)=median(nT1CE(wmT1CE));
        NormalizedWMMedianT2(s)=median(nT2(wmT2));
        NormalizedWMMedianFLAIR(s)=median(nFLAIR(wmFLAIR));

        commonFinite=isfinite(T1)&isfinite(T1CE)&isfinite(T2)&isfinite(FLAIR);
        differenceMap=nT2-nFLAIR;
        logRatioMap=log((max(nT2,0)+epsilonValue)./(max(nFLAIR,0)+epsilonValue));
        differenceMap(~commonFinite)=NaN;
        logRatioMap(~commonFinite)=NaN;
        inwardDistanceMM=bwdist(~wt)*distanceScaleMM;

        wtLog=logRatioMap(wt);wtDiff=differenceMap(wt);
        NaNCountLogRatio(s)=nnz(isnan(wtLog));
        InfCountLogRatio(s)=nnz(isinf(wtLog));
        NaNCountDifference(s)=nnz(isnan(wtDiff));
        InfCountDifference(s)=nnz(isinf(wtDiff));
        if any([NaNCountLogRatio(s),InfCountLogRatio(s), ...
                NaNCountDifference(s),InfCountDifference(s)]>0)
            error('Nonfinite value was found inside final WT maps.');
        end

        FWT(s,:)=regionFeatures(wt,logRatioMap,differenceMap,voxelVolumeMM3);
        for c=1:numel(coreDistancesMM)
            coreMask=wt&inwardDistanceMM>coreDistancesMM(c);
            FCore(s,:,c)=regionFeatures(coreMask,logRatioMap, ...
                differenceMap,voxelVolumeMM3);
        end

        if saveFinalMaps
            outDir=fullfile(finalMapRoot,sid);
            if ~exist(outDir,'dir'),mkdir(outDir);end
            FinalMapFolder{s}=outDir;
            FinalMismatchMap{s}=fullfile(outDir,'final_mismatch_logratio.nii.gz');
            FinalDifferenceMap{s}=fullfile(outDir,'final_t2_flair_difference.nii.gz');
            FinalDistanceMap{s}=fullfile(outDir,'final_boundary_distance_mm.nii.gz');
            FinalWTMap{s}=fullfile(outDir,'final_wt_mask.nii.gz');
            FinalNAWMMap{s}=fullfile(outDir,'final_nawm_mask.nii.gz');
            writeNiftiCompatible(single(replaceNonfinite(logRatioMap,0)), ...
                fullfile(outDir,'final_mismatch_logratio.nii'),infoT1,'single');
            writeNiftiCompatible(single(replaceNonfinite(differenceMap,0)), ...
                fullfile(outDir,'final_t2_flair_difference.nii'),infoT1,'single');
            writeNiftiCompatible(single(inwardDistanceMM), ...
                fullfile(outDir,'final_boundary_distance_mm.nii'),infoT1,'single');
            writeNiftiCompatible(uint8(wt), ...
                fullfile(outDir,'final_wt_mask.nii'),infoT1,'uint8');
            writeNiftiCompatible(uint8(nawm), ...
                fullfile(outDir,'final_nawm_mask.nii'),infoT1,'uint8');
        end
        ProcessingStatus{s}='SUCCESS';
    catch ME
        ProcessingStatus{s}='FAILED';
        ProcessingError{s}=ME.message;
        fprintf('  FAILED: %s\n',ME.message);
    end
end

Successful = strcmp(ProcessingStatus,'SUCCESS');
FinalAnalysisReady = Included & Successful;

%% Final manifest and feature tables
finalManifest=table(SubjectID,TumorGrade,Codel1p19q,FinalDecision, ...
    FinalAnalysisReady,ExclusionReason,QCDecisionBasis,WTSource,WTMaskPath, ...
    NAWMSource,NAWMMaskPath,T1File,T1CEFile,T2File,FLAIRFile, ...
    SegmentationFile,C2File,NeedsFinalRecalculation,ProcessingStatus, ...
    ProcessingError,GeometryMatch,WTVoxelCount,WTVolumeML,NAWMVoxelCount, ...
    NAWMVolumeML,ValidWMVoxelCountT1,ValidWMVoxelCountT1CE, ...
    ValidWMVoxelCountT2,ValidWMVoxelCountFLAIR,WMMedianT1,WMMedianT1CE, ...
    WMMedianT2,WMMedianFLAIR,NormalizedWMMedianT1, ...
    NormalizedWMMedianT1CE,NormalizedWMMedianT2,NormalizedWMMedianFLAIR, ...
    NaNCountLogRatio,InfCountLogRatio,NaNCountDifference,InfCountDifference, ...
    FinalMapFolder,FinalMismatchMap,FinalDifferenceMap,FinalDistanceMap, ...
    FinalWTMap,FinalNAWMMap,PreviousReviewDecision,PreviousQCReason);

wtFeatures=makeFeatureTable(SubjectID,TumorGrade,Codel1p19q, ...
    FinalAnalysisReady,FWT,featureNames,'WT');
core1=makeFeatureTable(SubjectID,TumorGrade,Codel1p19q, ...
    FinalAnalysisReady,FCore(:,:,1),featureNames,'Core1mm');
core2=makeFeatureTable(SubjectID,TumorGrade,Codel1p19q, ...
    FinalAnalysisReady,FCore(:,:,2),featureNames,'Core2mm');
core3=makeFeatureTable(SubjectID,TumorGrade,Codel1p19q, ...
    FinalAnalysisReady,FCore(:,:,3),featureNames,'Core3mm');
coreFeatures=[core1;core2;core3];

includedCases=finalManifest(FinalAnalysisReady,:);
excludedCases=finalManifest(Excluded | (Included & ~Successful),:);
qcDecisions=table(SubjectID,FinalDecision,ExclusionReason,QCDecisionBasis, ...
    WTSource,NAWMSource,PreviousReviewDecision,PreviousQCReason);

%% Summary
includedCodel=strcmp(Codel1p19q,'co-deleted') & FinalAnalysisReady;
includedNonCodel=strcmp(Codel1p19q,'non co-deleted') & FinalAnalysisReady;
Metric={'Input subjects';'Final INCLUDE decisions';'Final EXCLUDE decisions'; ...
    'Final processing successes';'Final processing failures'; ...
    'Final analysis-ready subjects';'Included co-deleted'; ...
    'Included non co-deleted';'Included grade 2';'Included grade 3'; ...
    'Cleaned WT subjects';'Cleaned NAWM subjects'; ...
    'Original WT subjects';'Pipeline-recomputed NAWM subjects'};
Count=[n;nnz(Included);nnz(Excluded);nnz(Successful); ...
    nnz(Included&~Successful);nnz(FinalAnalysisReady); ...
    nnz(includedCodel);nnz(includedNonCodel); ...
    nnz(FinalAnalysisReady&TumorGrade==2); ...
    nnz(FinalAnalysisReady&TumorGrade==3); ...
    nnz(FinalAnalysisReady&strcmp(WTSource,'CLEANED')); ...
    nnz(FinalAnalysisReady&strcmp(NAWMSource,'CLEANED')); ...
    nnz(FinalAnalysisReady&strcmp(WTSource,'ORIGINAL')); ...
    nnz(FinalAnalysisReady&strcmp(NAWMSource,'PIPELINE_RECOMPUTED'))];
PercentOfInput=100*Count/max(n,1);
summaryTable=table(Metric,Count,PercentOfInput);

Item={'Workbook';'Purpose';'Final cohort rule';'Excluded subjects'; ...
    'Cleaned WT subjects';'Original WT plus cleaned NAWM subjects'; ...
    'Standard subjects';'Mismatch formula';'Core definition'; ...
    'Primary downstream input';'Generated'};
Value={'UTSW_FinalCohort.xlsx'; ...
    'Frozen QC decisions, final masks, recalculated mismatch maps and fixed-core features'; ...
    'Manual visual QC plus successful standardized final recalculation'; ...
    strjoin(excludeIDs,' | ');strjoin(cleanedWTIDs,' | '); ...
    strjoin(originalWTCleanedNAWMIDs,' | '); ...
    'All remaining included subjects use original WT and recomputed standard NAWM'; ...
    'log((WM-normalized T2 + epsilon)/(WM-normalized FLAIR + epsilon))'; ...
    'WT voxels with inward boundary distance greater than 1, 2, or 3 mm'; ...
    '02_FinalManifest';runTime};
readMe=table(Item,Value);

Setting={'CodeVersion';'RunTime';'AuditWorkbook';'MismatchWorkbook'; ...
    'VisualQCWorkbook';'OutputWorkbook';'FinalMapRoot'; ...
    'WMProbabilityThreshold';'WMExclusionDistanceMM'; ...
    'MinimumSequenceSpecificWMVoxels';'CoreDistancesMM';'Epsilon'; ...
    'SaveFinalMaps';'ExcludedIDs';'CleanedWTIDs'; ...
    'OriginalWTCleanedNAWMIDs'};
SettingValue={versionText;runTime;auditWorkbook;mismatchWorkbook; ...
    visualQCWorkbook;outputWorkbook;finalMapRoot; ...
    num2str(wmProbabilityThreshold);num2str(wmExclusionDistanceMM); ...
    num2str(minimumSequenceSpecificWMVoxels);mat2str(coreDistancesMM); ...
    num2str(epsilonValue);logicalText(saveFinalMaps); ...
    strjoin(excludeIDs,' | ');strjoin(cleanedWTIDs,' | '); ...
    strjoin(originalWTCleanedNAWMIDs,' | ')};
settingsTable=table(Setting,SettingValue);

%% Write one consolidated workbook
if exist(outputWorkbook,'file')
    try,delete(outputWorkbook);
    catch ME,error('Close UTSW_FinalCohort.xlsx and rerun.\n%s',ME.message);end
end
writetable(readMe,outputWorkbook,'Sheet','00_ReadMe');
writetable(summaryTable,outputWorkbook,'Sheet','01_Summary');
writetable(finalManifest,outputWorkbook,'Sheet','02_FinalManifest');
writetable(includedCases,outputWorkbook,'Sheet','03_IncludedCases');
writetable(excludedCases,outputWorkbook,'Sheet','04_ExcludedCases');
writetable(wtFeatures,outputWorkbook,'Sheet','05_WTFeatures');
writetable(core1,outputWorkbook,'Sheet','06_Core1mmFeatures');
writetable(core2,outputWorkbook,'Sheet','07_Core2mmFeatures');
writetable(core3,outputWorkbook,'Sheet','08_Core3mmFeatures');
writetable(qcDecisions,outputWorkbook,'Sheet','09_QCDecisions');
writetable(settingsTable,outputWorkbook,'Sheet','10_Settings');
try,formatWorkbook(outputWorkbook);catch ME,warning('Workbook formatting skipped: %s',ME.message);end

fprintf('\n============================================================\n');
disp(summaryTable);
fprintf('Final workbook: %s\n',outputWorkbook);
fprintf('Final maps    : %s\n',finalMapRoot);
fprintf('============================================================\n');
end

%% Local functions
function f=regionFeatures(mask,L,D,voxelVolume)
f=nan(1,12);n=nnz(mask);f(11)=n;f(12)=n*voxelVolume/1000;
if n==0,return;end
l=L(mask);d=D(mask);valid=isfinite(l)&isfinite(d);l=l(valid);d=d(valid);
if isempty(l),return;end
pos=l>0;f(1)=mean(pos);f(2)=mean(l);f(3)=std(l,0);
if any(pos),f(4)=mean(l(pos));end
cc=bwconncomp(mask&isfinite(L)&L>0,26);
if cc.NumObjects>0
    sizes=cellfun(@numel,cc.PixelIdxList);f(5)=max(sizes)/n;
else
    f(5)=0;
end
f(6)=mean(d);f(7)=std(d,0);f(8)=median(d);f(9)=median(l);
f(10)=percentileLocal(l,75)-percentileLocal(l,25);
end

function T=makeFeatureTable(id,grade,codel,ready,F,names,region)
T=table(id,grade,codel,ready,repmat({region},numel(id),1), ...
    'VariableNames',{'SubjectID','TumorGrade','Codel1p19q', ...
    'FinalAnalysisReady','Region'});
for i=1:numel(names),T.(names{i})=F(:,i);end
end

function writeNiftiCompatible(data,path,info,dataType)
infoOut=info;
try,infoOut.Datatype=dataType;catch,end
try
    if strcmp(dataType,'uint8'),infoOut.BitsPerPixel=8;
    elseif strcmp(dataType,'single'),infoOut.BitsPerPixel=32;end
catch
end
try
    if isfield(infoOut,'Raw')
        if strcmp(dataType,'uint8')
            if isfield(infoOut.Raw,'datatype'),infoOut.Raw.datatype=2;end
            if isfield(infoOut.Raw,'bitpix'),infoOut.Raw.bitpix=8;end
        elseif strcmp(dataType,'single')
            if isfield(infoOut.Raw,'datatype'),infoOut.Raw.datatype=16;end
            if isfield(infoOut.Raw,'bitpix'),infoOut.Raw.bitpix=32;end
        end
        if isfield(infoOut.Raw,'scl_slope'),infoOut.Raw.scl_slope=1;end
        if isfield(infoOut.Raw,'scl_inter'),infoOut.Raw.scl_inter=0;end
    end
catch
end
try
    niftiwrite(data,path,infoOut,'Compressed',true);
catch
    niftiwrite(data,path,'Compressed',true);
end
end

function x=replaceNonfinite(x,value)
x(~isfinite(x))=value;
end

function q=percentileLocal(x,p)
x=x(isfinite(x));x=sort(x(:));
if isempty(x),q=NaN;return;end
r=1+(numel(x)-1)*p/100;lo=floor(r);hi=ceil(r);
if lo==hi,q=x(lo);else,q=x(lo)+(r-lo)*(x(hi)-x(lo));end
end

function assertVariables(T,names,sheetName)
for i=1:numel(names)
    if ~ismember(names{i},T.Properties.VariableNames)
        error('Column %s is missing from %s.',names{i},sheetName);
    end
end
end

function x=toCellText(v)
n=numel(v);x=repmat({''},n,1);
if iscell(v)
    for i=1:n
        q=v{i};
        if ischar(q),x{i}=q;
        elseif isstring(q),x{i}=char(q);
        elseif isnumeric(q)&&~isempty(q)&&isfinite(q),x{i}=num2str(q);
        end
    end
elseif isstring(v)||iscategorical(v)
    x=cellstr(v);
elseif ischar(v)
    x=cellstr(v);
elseif isnumeric(v)
    for i=1:n,if isfinite(v(i)),x{i}=num2str(v(i));end,end
end
end

function x=upperCellText(v)
x=toCellText(v);
for i=1:numel(x),x{i}=upper(x{i});end
end

function ok=allGeometryMatches(infos)
ok=true;refSize=double(infos{1}.ImageSize(:)');
refPixel=double(infos{1}.PixelDimensions(1:3));
refTransform=getTransform(infos{1});
for i=2:numel(infos)
    currentSize=double(infos{i}.ImageSize(:)');
    currentPixel=double(infos{i}.PixelDimensions(1:3));
    currentTransform=getTransform(infos{i});
    if numel(currentSize)~=numel(refSize)||any(currentSize~=refSize)|| ...
            any(abs(currentPixel-refPixel)>1e-4)
        ok=false;return;
    end
    if ~isempty(refTransform)&&~isempty(currentTransform)&& ...
            any(abs(currentTransform(:)-refTransform(:))>1e-3)
        ok=false;return;
    end
end
end

function T=getTransform(info)
T=[];
try
    if isfield(info,'Transform')&&~isempty(info.Transform)
        if isstruct(info.Transform)&&isfield(info.Transform,'T')
            T=double(info.Transform.T);
        elseif isobject(info.Transform)&&isprop(info.Transform,'T')
            T=double(info.Transform.T);
        end
    end
catch,T=[];end
end

function s=logicalText(x)
if x,s='true';else,s='false';end
end

function formatWorkbook(path)
if ~ispc,return;end
xl=[];wb=[];
try
    xl=actxserver('Excel.Application');xl.DisplayAlerts=false;
    wb=xl.Workbooks.Open(path);
    keep={'00_ReadMe','01_Summary','02_FinalManifest','03_IncludedCases', ...
        '04_ExcludedCases','05_WTFeatures','06_Core1mmFeatures', ...
        '07_Core2mmFeatures','08_Core3mmFeatures','09_QCDecisions', ...
        '10_Settings'};
    for i=wb.Worksheets.Count:-1:1
        ws=wb.Worksheets.Item(i);
        if ~any(strcmp(char(ws.Name),keep)),ws.Delete;end
    end
    for i=1:numel(keep)
        ws=wb.Worksheets.Item(keep{i});used=ws.UsedRange;
        ws.Rows.Item(1).Font.Bold=true;
        ws.Rows.Item(1).Interior.Color=hex2dec('D9EAF7');
        used.Columns.AutoFit;
        for c=1:used.Columns.Count
            if ws.Columns.Item(c).ColumnWidth>55,ws.Columns.Item(c).ColumnWidth=55;end
        end
        ws.Activate;xl.ActiveWindow.SplitRow=1;xl.ActiveWindow.FreezePanes=true;
        used.AutoFilter;
    end
    wb.Save;wb.Close(false);xl.Quit;
catch ME
    try,if ~isempty(wb),wb.Close(false);end,catch,end
    try,if ~isempty(xl),xl.Quit;end,catch,end
    rethrow(ME);
end
end
