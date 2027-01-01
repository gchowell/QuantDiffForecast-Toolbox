function qdfTestAICcCompatibility()
%QDFTESTAICCCOMPATIBILITY Exercise run_ensemble with audited saved forecasts.
% No optimizer needed. Octave requires table support (Tablicious).
global method1
src = fileparts(mfilename('fullpath'));
out = fullfile(src,'output');
if ~isfolder(out), mkdir(out); end
[~,tag] = fileparts(tempname);
tag = ['qdfAICc_' tag];
assert(isempty(dir(fullfile(src,'input',['*' tag '*']))));
assert(isempty(dir(fullfile(out,['*' tag '*']))));
previous = method1;
cleanup = onCleanup(@() restore(src,tag,previous)); %#ok<NASGU>

data = load(fullfile(src,'input','curve-flu1918SF.txt'));
data = data(1:21,:);
joint = [data data(:,2)+1];
changed = joint;
changed(8,3) = changed(8,3)+1;  % unselected response still enters the joint fit
shifted = data;
shifted(:,1) = shifted(:,1)+1;
make = @(name,x,aicc) fixture(src,tag,name,x,aicc);
fixed = make('fixed',data,110);
free = make('free',data,112);
normal = make('normal',data,112);
laplace = make('laplace',data,110);
wrongStart = make('wrongStart',data,110);
wrongData = make('wrongData',data,110);
multi = make('multi',joint,112);
other = make('other',changed,110);
later = make('later',shifted,112);
expNB = make('expNB',data,112);
pool = @(a,b,rule) run_ensemble({a,b},{'A','B'},rule,17,4,tag,'Plot',false);

for rule = {0,1,'akaike'}
    reject(@() pool(fixed,free,rule{1}));
end
reject(@() pool(fixed,normal,1));
reject(@() pool(fixed,multi,1));
reject(@() pool(multi,other,1));
reject(@() pool(fixed,later,1));
reject(@() pool(fixed,wrongStart,1));
reject(@() pool(fixed,wrongData,1));
assert(isempty(dir(fullfile(out,['*' tag '*.csv']))));

R = pool(fixed,free,'equal');
assert(isequal(R.weights,[0.5 0.5]));
% SEIR/Poisson and EXP/negative binomial use different states but score
% the same counts. Their two-unit AICc gap gives a weight ratio of exp(1).
R = pool(fixed,expNB,'akaike');
expected = [1 exp(-1)]/(1+exp(-1));
assert(max(abs(R.weights-expected)) < 1e-12);
assert(abs(R.performanceC_ens(1,1)-1) < 1e-12);
assert(all(isfinite(R.performanceF_ens)));
R = pool(laplace,normal,1);
assert(max(abs(R.weights-expected)) < 1e-12);
disp('Passed saved-forecast AICc compatibility and pooling checks.');
end

function reject(run)
try
    run();
catch err
    if ~strcmp(err.identifier,'QuantDiffForecast:IncompatibleAICc'), rethrow(err); end
    return
end
error('Expected incompatible AICc values to be rejected.');
end

function opts = fixture(src,tag,name,data,aicc)
cad = [tag name '.txt'];
save(fullfile(src,'input',cad),'data','-ascii');
opts = @() configured(cad,name,size(data,2)-1);
members = qdfForecastMembers({opts},1,src);
m = members{1};
file = qdf_forecast_matname(m.cad,m.modelName,m.config.vars,m.params.fixI0, ...
    m.method,m.dist,1,1,17,4,1);
status = qdfBootstrapStatus(1,1,1,0,0,true);
times = data(1,1)+(0:20)';
offset = 1+(aicc>110);
draw = [data(1:17,2);repmat(data(17,2),4,1)]+offset;
% Keep the runner's five-column layout with a controlled total score.
n = size(data,2)-1;
neff = quantdiffEffectiveN(17*n,n,m.params.fixI0);
[~,~,part2,k] = getAICc(m.method,m.dist,nnz(qdfFreeModelParams(m.params)), ...
    n*(~m.params.fixI0),1,neff);
F = struct('data',data,'data1',data(1:17,:),'datalatest',data,'data_all',data(:,2:end), ...
    'forecastConfig',m.config,'forecastSeries',m.series,'forecastingperiod',4, ...
    'bootstrapStatus',status,'bootstrapAccepted',true,'forecast1',draw, ...
    'forecast2',repmat(draw,1,status.predictiveDraws),'AICcs',[1 aicc aicc-part2 part2 k], ...
    'timevect1',data(1:17,1),'timevect_all',data(:,1),'timevect2',times, ...
    'MAECSS',offset,'MSECSS',offset^2,'PICSS',0,'WISCSS',offset, ...
    'MAEFSS',[],'MSEFSS',[],'PIFSS',[],'WISFSS',[]);
% Simulate a mislabeled saved window with intact configuration metadata.
if strcmp(name,'wrongStart'), F.AICcs(end,1) = 2; end
if strcmp(name,'wrongData'), F.data1(5,2) = F.data1(5,2)+1; end
save(fullfile(src,'output',file),'-struct','F','-mat');
end

function varargout = configured(cad,name,count)
global method1
if strcmp(name,'expNB')
    [varargout{1:9}] = options_forecast_EXP_flu1918_dist1_3();
else
    [varargout{1:9}] = options_forecast_SEIR_flu1918_dist1_1();
end
varargout{1} = cad;
varargout{6} = 1;
varargout{8}.fixI0 = double(~strcmp(name,'free'));
if strcmp(name,'normal'), method1 = 0; end  % retain Poisson bootstrap noise
if strcmp(name,'laplace'), method1 = 6; end
if count == 2
    varargout{9}.fit_index = [5 3];
    varargout{9}.fit_diff = [1 0];
end
end

function restore(src,tag,previous)
global method1
method1 = previous;
for folder = {'input','output'}
    root = fullfile(src,folder{1});
    files = dir(fullfile(root,['*' tag '*']));
    for i = 1:numel(files)
        delete(fullfile(root,files(i).name));
    end
end
end
