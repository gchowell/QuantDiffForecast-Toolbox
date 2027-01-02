function qdfTestForecastInvariance()
%QDFTESTFORECASTINVARIANCE Exercise individual, pooled and saved forecasts.
% No optimization or plotting. Octave requires table support (Tablicious).
checkQuantiles();
checkCumulativeScores();

global method1
src = fileparts(mfilename('fullpath'));
out = fullfile(src,'output');
if ~isfolder(out), mkdir(out); end
[~,tag] = fileparts(tempname);
tag = ['qdfInv_' tag];
assert(isempty(dir(fullfile(out,['*' tag '*']))));
previous = method1;
cleanup = onCleanup(@() restore(out,tag,previous)); %#ok<NASGU>

% Two audited saved runs at one origin, with 100 and 800 predictive draws.
[a,data,wisA] = fixture(src,[tag 'A'],5,1);
[b,~,wisB] = fixture(src,[tag 'B'],40,3);
cal = data(1:17,:);
args = {'Seed',17,'Save',false};
for kind = {'trend','flat_legacy','flat'}
    type = kind{1};
    ab = quantdiffCompareForecasts({a,b},[1 17],4,'Labels',{'A','B'},'Baseline',type,args{:});
    ba = quantdiffCompareForecasts({b,a},[1 17],4,'Labels',{'B','A'},'Baseline',type,args{:});
    count = 6000;
    if strcmp(type,'flat'), count = 200; end
    assert(ab.baseline_draws==count && ba.baseline_draws==count);
    assert(all(ab.perHorizon.baseline_draws==count));
    base = baselineForecast(cal,4,type,count,17,[],7);
    expected = quantdiffForecastScores(base,data,17,4);
    assert(isequal(ab.perHorizon.WIS_baseline,repmat(expected.perHorizon.WIS,2,1)));
    assert(isequal(ab.perHorizon.WIS_baseline,ba.perHorizon.WIS_baseline));
    assert(isequal(ab.summary.relWIS,flipud(ba.summary.relWIS)));
    baseline.(type) = expected.cumulative.WIS;
    relative.(type) = ab.summary.relWIS;
end

% The baseline budget is independent of the number of sampled plot paths.
opts = {'Plot',false,'Seed',17};
pool = @(n) run_ensemble({a,b},{'A','B'},'inverse_calibration_wis',17,4,tag,'Nens',n,opts{:});
small = pool(16);
large = pool(1000);
assert(small.baseline_draws==6000 && large.baseline_draws==6000);
assert(isequal(small.WIS_baselines,large.WIS_baselines));
assert(isequal(small.relWIS_models,large.relWIS_models));
assert(isequal(small.relWIS_ens,large.relWIS_ens));
actual = small.performanceF_ens_byhorizon{1}(:,6:7);
assert(all(all(abs(actual-[baseline.flat baseline.trend]) < 1e-10)));
assert(all(all(abs(squeeze(small.relWIS_models)-[relative.flat relative.trend]) < 1e-10)));
% Stored calibration WIS values are deliberately stale. Recompute from draws.
assert(max(abs(small.weights-[wisB wisA]/(wisA+wisB))) < 1e-12);

% Round up to complete antithetic pairs. Keep 200 empirical samples for flat.
custom = quantdiffCompareForecasts({a},[1 17],4,'Baseline','trend','BaselineDraws',1199,args{:});
flat = quantdiffCompareForecasts({a},[1 17],4,'Baseline','flat','BaselineDraws',1199,args{:});
solo = run_ensemble({a},{'A'},'equal',17,4,tag,'BaselineDraws',1199,opts{:});
assert(custom.baseline_draws==1200 && solo.baseline_draws==1200);
assert(flat.baseline_draws==200 && isequal(flat.perHorizon.WIS_baseline_through_lead,baseline.flat));
expected = quantdiffForecastScores(baselineForecast(cal,4,'trend',1200,17),data,17,4);
assert(isequal(custom.perHorizon.WIS_baseline,expected.perHorizon.WIS));
assert(abs(solo.WIS_baselines(2)-expected.summary.WIS) < 1e-10);
assert(abs(solo.WIS_baselines(1)-baseline.flat(end)) < 1e-10);
assert(isequal(solo.performanceC_ens,solo.performanceC_models(:,:,1)));
assert(isequal(solo.performanceF_ens,solo.performanceF_models(:,:,1)));
assert(abs(solo.relWIS_ens(2)-custom.summary.relWIS) < 1e-10);
% The selected saved calibration series must also agree. Otherwise the
% first member could silently supply a different reference history.
file = fullfile(out,small.files{1,2});
saved = load(file,'-mat');
saved.data1(5,2) = saved.data1(5,2)+1;
save(file,'-struct','saved','-mat');
for mode = 1:2
    caught = false;
    try
        if mode == 1
            quantdiffCompareForecasts({a,b},[1 17],4,'Baseline','trend',args{:});
        else
            pool(16);
        end
    catch err
        expectedIDs = {'quantdiffCompareForecasts:data','run_ensemble:data'};
        if ~strcmp(err.identifier,expectedIDs{mode}), rethrow(err); end
        caught = true;
    end
    assert(caught);
end
fprintf('Forecast quantiles, scores and baseline invariance passed.\n');
end

function checkQuantiles()
% A tied 2.5% endpoint changes coverage under interpolation. Row 3 tests
% all 23 exact CDF boundaries, including the lower of two central values.
data = [0 0; 1 0; 2 200];
draws = [zeros(1,400); zeros(1,10) ones(1,390); 400:-1:1];
[qc,qf,p] = computeQuantiles(data(1,:),draws,2);
assert(qf(1,2)==0 && isequal(qf(2,:),round(400*p)));
scores = quantdiffForecastScores(draws,data,1,2);
assert(scores.perHorizon.cover95(1)==1 && scores.perHorizon.median(2)==200);
c = scores.cumulative;
expected = [c.MAE c.MSE c.coverage95 c.WIS];
cases = {1, {draws}; [0.5 0.5], {draws,draws}; ...
         [1 0], {draws,777*ones(3,40)}; [0.5014 0.4986], {draws,[draws draws]}};
for i = 1:size(cases,1)
    members = cases{i,2};
    [Q,interval,modelQ] = getensemble_linearpool_from_curves(cases{i,1},members{:}, ...
        'ProbsOut',p,'QLevels',p,'Nens',0);
    assert(isequal(Q,[qc;qf]) && isequal(modelQ{1},Q));
    assert(isequal(interval,Q(:,[12 2 22])));
    [~,perf] = computeScoresFromQuantiles(Q,p,data,1,2);
    assert(all(all(abs(perf(:,2:5)-expected) < 1e-12)));
end
end

function checkCumulativeScores()
% Fractional losses over many leads expose differences in accumulation order.
d = reshape(1:53*240,53,240);
d = 8 + sin(d/13) + cos(d/43);
obs = [(1:53)' 8+2*sin((1:53)'/3)];
cal = obs(1:20,:);
[qc,qf,p] = computeQuantiles(cal,d,33);
Q = getensemble_linearpool_from_curves(1,d,'ProbsOut',p,'Nens',0);
assert(isequal(Q,[qc;qf]));
[~,pooled] = computeScoresFromQuantiles(Q,p,obs,20,33);
direct = quantdiffForecastScores(d,obs,20,33);
c = direct.cumulative;
[~,~,~,~,~,~,mse,mae,coverage] = computeforecastperformance(cal,obs,d,d,33);
[~,wis] = computeWIS(cal,obs,d,33);
assert(isequal(pooled(:,2:5),[c.MAE c.MSE c.coverage95 c.WIS]));
assert(isequal(pooled(:,2:5),[mae(:,2) mse(:,2) coverage(:,2) wis(:,2)]));
end

function [opts,data,wis] = fixture(src,name,B,offset)
opts = @() configured(name,B);
members = qdfForecastMembers({opts},1,src);
m = members{1};
data = m.data;
file = qdf_forecast_matname(m.cad,m.modelName,m.config.vars,m.params.fixI0, ...
    m.method,m.dist,1,1,17,4,1);
status = qdfBootstrapStatus(1,B,B,0,0,true,m.params);
draw = [data(1:17,2);repmat(data(17,2),4,1)] + offset;
predictive = repmat([draw draw+2],1,status.predictiveDraws/2);
wis = computeWIS(data(1:17,:),data,predictive,4);
F = struct('data',data,'data1',data(1:17,:),'datalatest',data,'data_all',data(:,2), ...
    'forecastConfig',m.config,'forecastSeries',m.series,'forecastingperiod',4, ...
    'bootstrapStatus',status,'bootstrapAccepted',true(1,B),'forecast1',repmat(draw,1,B), ...
    'forecast2',predictive,'AICcs',[1 110 100 10 2], ...
    'timevect1',data(1:17,1),'timevect_all',data(:,1),'timevect2',data(1:21,1), ...
    'MAECSS',offset,'MSECSS',offset^2,'PICSS',0,'WISCSS',100, ...
    'MAEFSS',[],'MSEFSS',[],'PIFSS',[],'WISFSS',[]);
save(fullfile(src,'output',file),'-struct','F','-mat');
end

function varargout = configured(name,B)
[varargout{1:9}] = options_forecast_SEIR_flu1918_dist1_1();
varargout{6} = B;
varargout{7}.name = name;
end

function restore(out,tag,previous)
global method1
method1 = previous;
files = dir(fullfile(out,['*' tag '*']));
for i = 1:numel(files)
    delete(fullfile(out,files(i).name));
end
end
