function testMultiSeriesExports
%TESTMULTISERIESEXPORTS Exercise native MATLAB fits, plots, scores and pools.
% Run from the toolbox folder. Only temporary copies of the code write files.
src = fileparts(mfilename('fullpath'));
flu = load(fullfile(src,'input','curve-flu1918SF.txt'));
data = [flu(1:20,:) 2*flu(1:20,2)+8];
work = tempname;
mkdir(work);
originalDir = pwd;
originalRng = rng;
cleanup = onCleanup(@() restoreWork(originalDir,originalRng,work)); %#ok<NASGU>
copyfile(fullfile(src,'*.m'),work);
mkdir(fullfile(work,'input'));
cd(work);
writematrix(data,fullfile('input','pair.txt'),'Delimiter','tab');
rng(1,'twister');
models = {@() forecastOptions(1), @() forecastOptions(2)};
labels = {'M1','M2'};
tokens = {'-series-1-fit_index-5-fit_diff-1','-series-2-fit_index-3-fit_diff-0'};

Run_Fit_ODEModel(@fitOptions,1,1,17);
plotFit_ODEModel(@fitOptions,1,1,17);
for k = 1:2
    Run_Forecasting_ODEModel(models{k},1,1,17,3);
end
plotForecast_ODEModel(models{1},1,1,17,3);
for j = 1:2
    R = quantdiffCompareForecasts(models,[1 17],3,'FitIndex',j,'Name','paired', ...
        'Labels',labels,'Baseline','none');
    E = run_ensemble(models,labels,-1,17,3,'paired','FitIndex',j,'Plot',false);
    assert(isequal(E.files,R.files) && strcmp(E.series.suffix,tokens{j}));
    assert(contains(R.files{1},tokens{j}));
    if j == 2
        % Each file follows its member's mapping. The joint output follows M1.
        assert(contains(R.files{2},'-series-2-fit_index-4-fit_diff-0'));
    end
    assert(isequal(R.perHorizon.observed,repmat(data(18:20,j+1),2,1)));
end

% Check after BOTH writes so overwriting either series fails the test.
for j = 1:2
    for h = [0 3]
        suffix = sprintf('-model_name-pair1%s-*-horizon-%d-demo-counts.csv',tokens{j},h);
        checkExports(suffix,data(1:17+h,j+1));
        if h > 0
            T = readtable(oneFile(['scores-byhorizon' suffix]));
            assert(isequal(T.observed,data(18:20,j+1)));
            oneFile(['performance-forecasting' suffix]);
        end
    end
    pool = ['-model_name-paired-*-demo-counts' tokens{j} '.csv'];
    checkExports(pool,data(:,j+1));
    oneFile(['performance-forecasting' pool]);
    oneFile(['ensemble-weights' pool]);
    oneFile(['performancemetrics-paired-*-demo-counts' tokens{j} '.mat']);
    for part = {'summary','byhorizon','perhorizon'}
        oneFile(['scores-comparison-paired-' part{1} tokens{j} '.csv']);
    end
end
disp('Passed multi-series fit, forecast, plot, comparison and ensemble export checks.');
end

function checkExports(suffix,observed)
T = readtable(oneFile(['Forecast' suffix]));
Q = readmatrix(oneFile(['quantile' suffix]),'NumHeaderLines',1);
assert(isequal(T.data,observed) && isequal(T.predictive_median,Q(:,12)));
oneFile(['performance-calibration' suffix]);
end

function path = oneFile(pattern)
matches = dir(fullfile('output',pattern));
assert(isscalar(matches),'Expected exactly one output matching %s.',pattern);
path = fullfile(matches.folder,matches.name);
end

function varargout = forecastOptions(k)
[varargout{1:15}] = options_forecast_SEIR_flu1918_dist1_1;
varargout{1} = 'pair';
varargout{2} = 'demo';
varargout{3} = 'counts';
varargout{5} = 1;
varargout{6} = 4;
varargout{7}.name = sprintf('pair%d',k);
varargout{8}.useParallel = false;
varargout{9}.fit_index = [5 2+k];
varargout{9}.fit_diff = [1 0];
varargout{15} = 0;
end

function varargout = fitOptions()
[opts{1:15}] = forecastOptions(1);
varargout = opts([1:9 12:15]);
end

function restoreWork(originalDir,originalRng,work)
close all
cd(originalDir);
rng(originalRng);
rmdir(work,'s');
end
