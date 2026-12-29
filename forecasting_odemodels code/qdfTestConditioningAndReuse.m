function qdfTestConditioningAndReuse
% Integration checks for conditional fits and validated comparison inputs.
% In Octave, load statistics and datatypes. The fit check uses fminsearch on
% the production ode15s objective. The comparison checks use known draws.
global model params vars method1 timevect ydata
previous = {model,params,vars,method1,timevect,ydata};
restore = onCleanup(@() restoreGlobals(previous)); %#ok<NASGU>
src = fileparts(mfilename('fullpath'));
[~,~,~,~,~,~,model,params,vars] = options_forecast_SEIR_flu1918_dist1_3;
params.num = numel(params.label);
data = load(fullfile(src,'input','curve-flu1918SF.txt'));
timevect = data(1:17,1);
ydata = data(1:17,2);
seed = [params.initial,ydata(1),1,1];
score = @(x) fitScore(x,seed);
[estimate, loss, flag] = fminsearch(score,[0.77 1.6],optimset('TolX',1e-7,'TolFun',1e-8));
assert(flag > 0 && max(abs(estimate - [0.77210 1.69302])) < 0.001);
assert(abs(loss + 845.43636) < 0.001);
fprintf('Conditional influenza fit: beta %.6f, alpha %.6f, objective %.6f.\n',estimate,loss);

% Check absolute count likelihoods against probability masses for two series.
y = [4;3;6;9;7;11];
mu = [4;5;6;9;8;10];
alpha = 1.4; d = 1.3;
for fixed = [0 1]
    keep = true(6,1);
    if fixed, keep([1 4]) = false; end
    for method = [1 3 4 5]
        if method == 1
            logp = log(poisspdf(y,mu));
        else
            powers = [1 2 d];
            r = mu.^(2-powers(method-2))./alpha;
            logp = log(nbinpdf(y,r,r./(r+mu)));
        end
        f = quantdiffObjectiveValue(mu,y,method,alpha,d,2,fixed);
        adj = quantdiffAICcCountAdjustment(method,y,2,fixed,alpha,d);
        assert(abs(f+adj+sum(logp(keep))) < 1e-9);
    end
end

out = fullfile(src,'output');
if ~isfolder(out), mkdir(out); end
[~,tag] = fileparts(tempname);
free = @() testOptions(tag,false);
same = @() testOptions(tag,true);
fixed = @() testOptions([tag '-fixed'],true);
members = qdfForecastMembers({free,fixed},1,src);
files = cell(1,2);
for k = 1:2
    m = members{k};
    files{k} = fullfile(out,qdf_forecast_matname(m.cad,m.modelName,m.index,m.params.fixI0, ...
        m.method,m.dist,1,1,17,10));
    assert(~isfile(files{k}));
end
cleanup = onCleanup(@() removeFixtures(files)); %#ok<NASGU>
compare = @(opts) quantdiffCompareForecasts(opts,[1 17],10,'Save',false,'Baseline','none');
expectError(@() quantdiffCompareForecasts({free,same},[1 17],10,'Run',true), ...
    'QuantDiffForecast:forecastCollision');
assert(~isfile(files{1}));
data1 = data(1:17,:); datalatest = data;
bootstrapStatus = qdfBootstrapStatus(1,1,1,0,0,true);
bootstrapAccepted = true; %#ok<NASGU>
for k = 1:2
    forecastConfig = members{k}.config; %#ok<NASGU>
    forecast2 = repmat(data(1:27,2) + (k-1)*100,1,bootstrapStatus.predictiveDraws); %#ok<NASGU>
    save(files{k},'data','forecastConfig','data1','datalatest','forecast2', ...
        'bootstrapStatus','bootstrapAccepted','-mat');
end
R = compare({free,fixed});
assert(R.summary.WIS(1)==0 && R.summary.WIS(2)>0 && all(R.summary.nTargets==10));
% A shared gap in the scoring observations is allowed. Different gaps are not.
datalatest(19,2) = NaN;
for k = 1:2
    forecastConfig = members{k}.config; %#ok<NASGU>
    forecast2 = repmat(data(1:27,2) + (k-1)*100,1,bootstrapStatus.predictiveDraws); %#ok<NASGU>
    save(files{k},'data','forecastConfig','data1','datalatest','forecast2', ...
        'bootstrapStatus','bootstrapAccepted','-mat');
    if k == 1
        expectError(@() compare({free,fixed}),'quantdiffCompareForecasts:data');
    end
end
R = compare({free,fixed});
assert(all(R.summary.nTargets == 9) && all(isnan(R.summary.coverage95)));
assert(isequaln(R.byHorizon.coverage95(1:3),[100;NaN;100]));
expectError(@() compare({same}), 'QuantDiffForecast:forecastMismatch');
expectError(@() run_ensemble({same},{'fixed'},-1,17,10,'unused','Plot',false), ...
    'QuantDiffForecast:forecastMismatch');
% An optional field may be absent. A valid configuration with missing
% required ensemble fields must still produce the ensemble's own error.
partial = qdfLoadForecastMember(files{1},members{1},'forecast1','forecast2');
assert(isequal(fieldnames(partial),{'forecast2'}));
assert(isequal(partial.forecast2,repmat(data(1:27,2),1,bootstrapStatus.predictiveDraws)));
expectError(@() run_ensemble({free},{'free'},-1,17,10,'unused','Plot',false), ...
    'run_ensemble:vars');
forecastConfig = members{1}.config;
forecastConfig.version = 1; %#ok<NASGU> % configuration before the likelihood fixes
save(files{1},'data','forecastConfig','data1','datalatest','forecast2','-mat');
expectError(@() compare({free}), 'QuantDiffForecast:unverifiedForecast');
forecastConfig = members{1}.config; %#ok<NASGU>
data(8,2) = data(8,2)+1;
save(files{1},'data','forecastConfig','data1','datalatest','forecast2','-mat');
expectError(@() compare({free}), 'QuantDiffForecast:forecastMismatch');
save(files{1},'data1','datalatest','forecast2','-mat');
expectError(@() compare({free}), 'QuantDiffForecast:unverifiedForecast');
% A flat counter fits zero increments exactly. A positive increment at
% zero mean is rejected by the optimizer and by strict final evaluation.
model.fc = @(t,x,z,extra) zeros(size(x));
timevect = (0:2)';
ydata = [seed(5);0;0];
method1 = 3;
[val,curve] = parameterSearchODE(seed);
assert(val == 0 && isequal(curve,ydata));
ydata(3) = 1;
assert(parameterSearchODE(seed) == Inf);
expectError(@() strictScore(seed),'QuantDiffForecast:InvalidObjective');
disp('Passed likelihood, zero-mean fits, saved configuration, scoring and legacy-file checks.');
end

function strictScore(seed)
[~,curve] = parameterSearchODE(seed); %#ok<ASGLU>
end

function s = fitScore(x,seed)
if any(x<=0), s=Inf; return; end
seed([1 6]) = x;
s = parameterSearchODE(seed);
end

function varargout = testOptions(tag, fixedBeta)
[varargout{1:15}] = options_forecast_SEIR_flu1918_dist1_3;
varargout{6} = 1;
varargout{7}.name = tag;
if fixedBeta
    varargout{8}.fixed(1) = 1;
    varargout{8}.initial(1) = 0.30;
end
end

function expectError(fn,id)
try
    fn();
catch err
    if strcmp(err.identifier,id), return; end
    rethrow(err);
end
error('QuantDiffForecast:test','Expected %s',id);
end

function removeFixtures(files)
for k = 1:numel(files)
    if isfile(files{k}), delete(files{k}); end
end
end

function restoreGlobals(previous)
global model params vars method1 timevect ydata
[model,params,vars,method1,timevect,ydata] = previous{:};
end
