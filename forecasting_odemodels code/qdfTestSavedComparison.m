function qdfTestSavedComparison()
%QDFTESTSAVEDCOMPARISON Test real comparison tables made from controlled draws.
% The short history cannot supply a flat interval. Only the long history
% contributes to the denominator and numerator of the relative score.
% In Octave this test requires table support (tested with Tablicious).
global method1
previous = method1;
restore = onCleanup(@() restoreMethod(previous)); %#ok<NASGU>
src = fileparts(mfilename('fullpath'));
[~,tag] = fileparts(tempname);
opts = @() configured(tag);
members = qdfForecastMembers({opts},1,src);
member = members{1};
data = member.data;
forecastConfig = member.config;
bootstrapStatus = qdfBootstrapStatus(1,1,1,0,0,true);
bootstrapAccepted = true;
out = fullfile(src,'output');
if ~isfolder(out), mkdir(out); end
lengths = [10 17];
files = cell(1,2);
for i = 1:2
    files{i} = fullfile(out,qdf_forecast_matname(member.cad,member.modelName, ...
        member.index,member.params.fixI0,member.method,member.dist,1,1,lengths(i),4));
    assert(~isfile(files{i}));
end
cleanup = onCleanup(@() removeFiles(files)); %#ok<NASGU>
for i = [2 1]
    w = lengths(i);
    data1 = data(1:w,:);
    datalatest = data;
    offset = 2 + 6*(w==10);
    forecast2 = repmat(data(1:w+4,2) + offset,1,bootstrapStatus.predictiveDraws);
    save(files{i},'data','forecastConfig','data1','datalatest','forecast2', ...
        'bootstrapStatus','bootstrapAccepted','-mat');
end
compare = @(windows,base,a) quantdiffCompareForecasts({opts},windows,4, ...
    'Save',false,'Baseline',base,'Aggregate',a);
short = compare([1 10],'flat',1);
off = compare([1 10],'none',1);
long = compare([1 17],'flat',1);
both = compare([1 10;1 17],'flat',1);
assert(short.summary.nTargetsModel == 4 && short.summary.nTargetsBaseline == 0);
assert(short.summary.WIS == off.summary.WIS && short.summary.nTargets == off.summary.nTargets);
assert(abs(short.summary.MAE-8) < 1e-10 && abs(short.summary.WIS-8) < 1e-10);
assert(isnan(short.summary.relWIS) && isnan(short.summary.WIS_paired));
assert(both.summary.nTargetsModel == 8 && both.summary.nTargetsBaseline == 4);
assert(abs(both.summary.WIS-5) < 1e-10 && abs(both.summary.WIS_paired-2) < 1e-10);
assert(both.summary.relWIS == long.summary.relWIS);
assert(all(both.byHorizon.nWindowsBaseline == 1) && all(both.byHorizon.nWindowsModel == 2));

% Two fractional observations add up to an integer. Validate before summing.
datalatest(11:12,2) = [3.5;4.5];
save(files{1},'data','forecastConfig','data1','datalatest','forecast2', ...
    'bootstrapStatus','bootstrapAccepted','-mat');
try
    compare([1 10],'flat',2);
    error('Expected an invalid count error before aggregation.');
catch err
    if ~strcmp(err.identifier,'QuantDiffForecast:InvalidCount'), rethrow(err); end
end
disp('Passed mixed-history comparison and count checks on saved forecasts.');
end

function varargout = configured(tag)
[varargout{1:15}] = options_forecast_SEIR_flu1918_dist1_3();
varargout{6} = 1;
varargout{7}.name = tag;
end

function removeFiles(files)
for k = 1:numel(files)
    if isfile(files{k}), delete(files{k}); end
end
end

function restoreMethod(value)
global method1
method1 = value;
end
