function qdfTestSeriesIntegrity
%QDFTESTSERIESINTEGRITY Octave/MATLAB mapping and file identity regression.
% No fitting, graphics or add-on toolboxes are needed.
global method1
oldMethod = method1;
work = tempname;
mkdir(work);
cleanup = onCleanup(@() restore(work,oldMethod)); %#ok<NASGU>
mkdir(fullfile(work,'input'));

% Column one after time measures increments of state 5. The next measures
% levels of state 3. Include column-vector options and logical flags.
v = struct('initial',zeros(1,5),'fit_index',[5;3],'fit_diff',[true;false]);
S = zeros(3,5);
S(:,5) = [3;10;23];
S(:,3) = [99;88;77];
assert(isequal(quantdiffObservationCurve(S,v),[3;7;13;99;88;77]));
a = qdfSeriesInfo(v,1);
b = qdfSeriesInfo(v,2);
assert(strcmp(a.token,'-series-1-fit_index-5-fit_diff-1') && strcmp(a.token,a.suffix));
assert(strcmp(b.token,'-series-2-fit_index-3-fit_diff-0') && strcmp(b.token,b.suffix));
name = @(vars,j) qdf_forecast_matname('example','M',vars,1,3,3,1,1,17,10,j);
legacy = qdf_forecast_matname('example.txt','M',5,1,3,3,1,1,17,10);
single = v;
single.fit_index = 5;
single.fit_diff = 1;
one = qdfSeriesInfo(single,1);
assert(isempty(one.suffix) && strcmp(name(single,1),legacy));
assert(strcmp(legacy,['Forecast-ODEModel-example.txt-model_name-M-fit_index-5-fixI0-1' ...
    '-method-3-dist-3-tstart-1-tend-1-calibrationperiod-17-forecastingperiod-10.mat']));
assert(strcmp(name(v,2),strrep(legacy,'-fit_index-5',b.token)));
assert(~strcmp(name(v,1),name(v,2)));
other = v;
other.fit_diff(2) = 1;
assert(~strcmp(name(v,2),name(other,2)));
other.fit_index = [3 5];
assert(~strcmp(name(v,1),name(other,2)));

for bad = {0,-1,3,1.5,Inf,NaN,1i,[],[1 2],'1',true}
    mustFail(@() qdfSeriesInfo(v,bad{1}),'InvalidSeriesPosition');
end
for bad = {[1 0],[1 2.5],[5 6],[1 NaN],[3 Inf],[1 1i],[],[1 2;3 4],'12'}
    other = v;
    other.fit_index = bad{1};
    mustFail(@() qdfValidateSeries(other),'InvalidFitIndices');
end
for bad = {[0 NaN],[0 -1],[1 2],[1 .5],[0 1i],0,[],'10'}
    other = v;
    other.fit_diff = bad{1};
    mustFail(@() qdfValidateSeries(other),'InvalidFitDiff');
end
other = v;
other.fit_index = [5 5];
mustFail(@() quantdiffObservationCurve(S,other),'DuplicateFitIndex');
mustFail(@() name(other,1),'DuplicateFitIndex');

% Reproduce a series mix-up with the same joint data and configuration.
data = [(0:2)' [3;7;13] S(:,3)];
save(fullfile(work,'input','example.txt'),'data','-ascii');
options = {@exampleOptions};
[members,selection] = qdfForecastMembers(options,2,work);
assert(isequal(selection,b));
member = members{1};
assert(isequal(member.series,b));
mustFail(@() qdfForecastMembers(options,0,work),'InvalidSeriesPosition');
mustFail(@() qdfForecastMembers(options,3,work),'InvalidSeriesPosition');
forecastConfig = member.config; %#ok<NASGU>
forecast2 = S(:,3);
file = fullfile(work,name(v,2));
save(file,'forecastConfig','data','forecast2','-mat');
readSlice = @() qdfLoadForecastMember(file,member,'forecast2');
mustFail(readSlice,'unverifiedSeries');
forecastSeries = a; %#ok<NASGU>
save(file,'forecastSeries','forecastConfig','data','forecast2','-mat');
mustFail(readSlice,'seriesMismatch');
forecastSeries = b; %#ok<NASGU>
save(file,'forecastSeries','forecastConfig','data','forecast2','-mat');
mustFail(readSlice,'UnverifiedBootstrap');
bootstrapStatus = qdfBootstrapStatus(1,20,19,1,0,true);
bootstrapAccepted = [true(1,18) false true];
save(file,'bootstrapStatus','bootstrapAccepted','-append','-mat');
mustFail(readSlice,'UnverifiedBootstrap');  % extra or missing columns
forecast2 = repmat(S(:,3),1,bootstrapStatus.predictiveDraws);
save(file,'forecast2','-append','-mat');
[F,checked] = qdfLoadForecastMember(file,member,'forecast2');
assert(isequal(F.forecast2,forecast2) && strcmp(checked.status,'REVIEW'));
bootstrapAccepted(19) = true;
save(file,'bootstrapAccepted','-append','-mat');
mustFail(readSlice,'UnverifiedBootstrap');  % mismatched mask
bootstrapStatus = qdfBootstrapStatus(1,20,20,0,0,true);
forecast2 = repmat(S(:,3),1,bootstrapStatus.predictiveDraws);
save(file,'bootstrapStatus','forecast2','-append','-mat');
F = readSlice();
assert(isequal(F.forecast2,forecast2));
% A subsequent failure must block reuse of a previously issued file.
bootstrapStatus = qdfBootstrapStatus(1,20,18,2,0,true);
failed = fullfile(work,regexprep(name(v,2),'^Forecast-','BootstrapAudit-'));
save(failed,'bootstrapStatus','-mat');
mustFail(readSlice,'BootstrapFailed');
delete(failed);
save(file,'bootstrapStatus','-append','-mat');
mustFail(readSlice,'BootstrapFailed');
% Use the first member's state and flag when tagging outputs, even when
% just the second member has multiple responses. Input names stay unchanged.
data = data(:,1:2);
save(fullfile(work,'input','single.txt'),'data','-ascii');
[first,only] = qdfForecastMembers({@singleOptions},1,work);
assert(isempty(only.suffix));
[group,mixed] = qdfForecastMembers({@singleOptions,@exampleOptions},1,work);
assert(isequal(first{1}.series,group{1}.series) && isequal(group{2}.series,a));
assert(strcmp(mixed.suffix,'-series-1-fit_index-4-fit_diff-0'));
mustFail(@() qdfForecastMembers({@exampleOptions,@singleOptions},2,work),'InvalidSeriesPosition');
disp('Passed observation mapping, filenames, selectors and saved series identity checks.');
end

function varargout = exampleOptions()
[varargout{1:15}] = options_forecast_SEIR_flu1918_dist1_3;
varargout{1} = 'example';
varargout{6} = 20;
varargout{7}.name = 'M';
varargout{9}.fit_index = [5 3];
varargout{9}.fit_diff = [1 0];
end

function varargout = singleOptions()
[varargout{1:15}] = exampleOptions();
varargout{1} = 'single';
varargout{9}.fit_index = 4;
varargout{9}.fit_diff = 0;
end

function mustFail(fn,id)
try
    fn();
catch err
    if strcmp(err.identifier,['QuantDiffForecast:' id]), return; end
    rethrow(err);
end
error('QuantDiffForecast:test','Expected %s',id);
end

function restore(work,previous)
global method1
method1 = previous;
rmdir(work,'s');
end
