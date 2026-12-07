function export_utsw_derived_data(finalCohortWorkbook, histogramWorkbook, ...
    tailWorkbook, sensitivityWorkbook, ageAdjustedWorkbook, outputDir, ...
    pseudonymizeIDs)
% EXPORT_UTSW_DERIVED_DATA Export de-identified patient-level derived tables.
% MATLAB R2019a compatible.
%
% Outputs:
%   subject_level_primary_features.csv
%   histogram_features_long.csv
%   spatial_features.csv
%   common_fold_assignments.csv
%   data_dictionary.csv
%   id_mapping_private.csv (only when pseudonymizeIDs=true; DO NOT publish)
%
% This function does not export source-image paths, DICOM identifiers,
% acquisition dates, QC notes, or local filesystem paths.

if nargin < 7 || isempty(pseudonymizeIDs), pseudonymizeIDs = true; end
if nargin < 6 || isempty(outputDir), outputDir = fullfile(pwd,'derived_data_export'); end
if ~exist(outputDir,'dir'), mkdir(outputDir); end
inputs={finalCohortWorkbook,histogramWorkbook,tailWorkbook,sensitivityWorkbook,ageAdjustedWorkbook};
for i=1:numel(inputs)
    if ~exist(inputs{i},'file'), error('Required workbook not found: %s',inputs{i}); end
end

F=readtable(finalCohortWorkbook,'Sheet','02_FinalManifest');
if ismember('FinalAnalysisReady',F.Properties.VariableNames)
    F=F(logical(F.FinalAnalysisReady),:);
end
originalID=upperCellText(F.SubjectID);
if pseudonymizeIDs
    StudyID=arrayfun(@(i)sprintf('S%03d',i),(1:height(F))','UniformOutput',false);
else
    StudyID=originalID;
end
idMap=table(originalID,StudyID,'VariableNames',{'OriginalSubjectID','StudyID'});
if pseudonymizeIDs
    writetable(idMap,fullfile(outputDir,'id_mapping_private.csv'));
end

T=readtable(tailWorkbook,'Sheet','02_SubjectFeatures');
T.SubjectID=upperCellText(T.SubjectID);
[ok,row]=ismember(originalID,T.SubjectID); if ~all(ok), error('Tail features missing subjects.'); end
T=T(row,:);

S=readtable(sensitivityWorkbook,'Sheet','01_SubjectFeatures');
S.SubjectID=upperCellText(S.SubjectID);
[ok,row]=ismember(originalID,S.SubjectID); if ~all(ok), error('Sensitivity features missing subjects.'); end
S=S(row,:);

Outcome=normalizeOutcome(F.Codel1p19q);
Primary=table(StudyID,Outcome,double(F.TumorGrade==3),double(F.WTVolumeML), ...
    'VariableNames',{'StudyID','OutcomeCodeleted','Grade3','WTVolumeML'});
copyVars={'Core3mmT1CEP90','P90DeepCoreFraction'};
for i=1:numel(copyVars), Primary.(copyVars{i})=double(T.(copyVars{i})); end
sensVars={'Age','ManualSegmentation','FieldStrength','WTSphericity','WTElongation', ...
    'WTBoundingBoxOccupancy','C3_D5_GeometryDeepFraction', ...
    'C3_D5_EnrichmentDifference','C3_D5_EnrichmentRatio','Core3T1P90'};
for i=1:numel(sensVars)
    if ismember(sensVars{i},S.Properties.VariableNames), Primary.(sensVars{i})=S.(sensVars{i}); end
end
if ismember('ScannerManufacturer',S.Properties.VariableNames)
    Primary.ScannerManufacturer=S.ScannerManufacturer;
end
writetable(Primary,fullfile(outputDir,'subject_level_primary_features.csv'));

H=readtable(histogramWorkbook,'Sheet','02_HistogramFeatures');
H.SubjectID=upperCellText(H.SubjectID);
[ok,row]=ismember(H.SubjectID,originalID); if ~all(ok), error('Unknown subject in histogram table.'); end
H.StudyID=StudyID(row);
remove={'SubjectID','Status','Error'};
remove=remove(ismember(remove,H.Properties.VariableNames)); H(:,remove)=[];
H=movevars(H,'StudyID','Before',1);
writetable(H,fullfile(outputDir,'histogram_features_long.csv'));

Spatial=T; Spatial.StudyID=StudyID;
remove={'SubjectID','P90MapPath','P95MapPath','QCPath','Status','Error'};
remove=remove(ismember(remove,Spatial.Properties.VariableNames)); Spatial(:,remove)=[];
Spatial=movevars(Spatial,'StudyID','Before',1);
writetable(Spatial,fullfile(outputDir,'spatial_features.csv'));

Fold=readtable(ageAdjustedWorkbook,'Sheet','01_FoldAssignments');
Fold.subjectID=upperCellText(Fold.subjectID);
[ok,row]=ismember(Fold.subjectID,originalID); if ~all(ok), error('Unknown subject in fold table.'); end
Fold.StudyID=StudyID(row);
remove=intersect({'subjectID'},Fold.Properties.VariableNames); Fold(:,remove)=[];
Fold=movevars(Fold,'StudyID','Before',1);
writetable(Fold,fullfile(outputDir,'common_fold_assignments.csv'));

TableName={'subject_level_primary_features';'histogram_features_long';'spatial_features';'common_fold_assignments'};
Description={ ...
    'Primary patient-level analysis variables'; ...
    'Long-format 456-candidate histogram feature table'; ...
    'Patient-level upper-tail spatial feature table'; ...
    'Repeated common cross-validation fold assignments'};
Dictionary=table(TableName,Description);
writetable(Dictionary,fullfile(outputDir,'data_dictionary.csv'));

fprintf('Derived-data export completed: %s\n',outputDir);
if pseudonymizeIDs
    fprintf('IMPORTANT: id_mapping_private.csv was created for local verification only. Do not publish it.\n');
end
end
function x=upperCellText(v)
if iscell(v),x=v;elseif isstring(v)||iscategorical(v),x=cellstr(v);else,x=cellstr(string(v));end
for i=1:numel(x),x{i}=upper(strtrim(char(x{i})));end
x=x(:);
end
function y=normalizeOutcome(v)
if islogical(v),y=v(:);return;end
if isnumeric(v),y=double(v(:))==1;return;end
x=upperCellText(v); y=strcmpi(x,'CO-DELETED')|strcmpi(x,'CODELETED')|strcmpi(x,'TRUE')|strcmpi(x,'1');
end
