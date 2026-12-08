function testProspectiveForecastCSV()
% Exercise the MATLAB runner, plotter and ensemble using a truncated influenza file.
source = fileparts(mfilename('fullpath'));
flu = load(fullfile(source, 'input', 'curve-flu1918SF.txt'));
work = tempname;
mkdir(work);
originalDir = pwd;
originalRng = rng;
cleanup = onCleanup(@() restoreWork(originalDir, originalRng, work)); %#ok<NASGU>
copyfile(fullfile(source, '*.m'), work);
mkdir(fullfile(work, 'input'));
cd(work);
writematrix(flu(1:17,:), fullfile('input', 'issued.txt'));
qdfTestOptions('options_forecast_SEIR_flu1918_dist1_3', 'options_issued', ...
    'cadfilename1=''curve-flu1918SF'';', 'cadfilename1=''issued'';', ...
    'getperformance=1;', 'getperformance=0;', 'B=300;', 'B=4;', ...
    'params.useParallel=true;', 'params.useParallel=false;', 'printscreen1=1;', 'printscreen1=0;');
rng(1, 'twister');
Run_Forecasting_ODEModel(@options_issued, 1, 1, 17, 10);
single = checkCSV('Forecast-model_name-SEIR*.csv', flu);
plotForecast_ODEModel(@options_issued, 1, 1, 17, 10);
replotted = checkCSV('Forecast-model_name-SEIR*.csv', flu);
assert(isequal(single.predictive_median, replotted.predictive_median));
run_ensemble({@options_issued}, {'SEIR'}, -1, 17, 10, 'issued-pool', 'Plot', false);
checkCSV('Forecast-model_name-issued-pool*.csv', flu);
checkFirstDraws(1, flu(1,2));

qdfTestOptions('options_issued', 'options_issued_free', ...
    'params.fixI0=1;', 'params.fixI0=0;', 'B=4;', 'B=16;');
rng(1, 'twister');
Run_Forecasting_ODEModel(@options_issued_free, 1, 1, 17, 10);
checkCSV('Forecast-model_name-SEIR*fixI0-0-*.csv', flu);
checkFirstDraws(0, flu(1,2));
end

function checkFirstDraws(fixed, observed)
files = dir(fullfile('output', sprintf('Forecast-ODEModel-*fixI0-%d-*.mat', fixed)));
assert(isscalar(files));
F = load(fullfile(files.folder, files.name), 'f_model1_sims', 'forecast_model12', 'data1');
assert(F.data1(1,2) == observed);
if fixed
    assert(all(F.f_model1_sims(1,:) == observed) && all(F.forecast_model12(1,:) == observed));
else
    assert(std(F.f_model1_sims(1,:)) > 0 && std(F.forecast_model12(1,:)) > 0);
end
end

function T = checkCSV(pattern, flu)
file = dir(fullfile('output', pattern));
assert(isscalar(file));
T = readtable(fullfile(file.folder, file.name));
assert(isequal(T.time, flu(1:27,1)));
assert(isequal(T.data(1:17), flu(1:17,2)) && all(isnan(T.data(18:27))));
[matched, rows] = ismember(flu(18:27,1), T.time);
assert(all(matched) && all(isfinite(T.predictive_median(rows))));
end

function restoreWork(originalDir, originalRng, work)
cd(originalDir);
rng(originalRng);
rmdir(work, 's');
end
