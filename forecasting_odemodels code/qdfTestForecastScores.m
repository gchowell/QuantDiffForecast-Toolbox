function results = qdfTestForecastScores()
%QDFTESTFORECASTSCORES  Checks of the per-horizon forecast scores (quantdiffForecastScores).
%
%   qdfTestForecastScores            run the ten checks and print a verdict each
%   results = qdfTestForecastScores  also return {name, verdict, detail}
%
%   Run it from the toolbox code folder. No model is fitted, so it takes a few
%   seconds.
%   The checks use a fixed matrix of predictive draws (5 calibration rows,
%   6 forecast steps, 201 draws) and compare with an independent Python
%   calculation using order statistic ceil(p * 201) at each probability p.
%
%   Checks
%     1  the running means of the per-horizon scores equal the existing scores
%        (computeforecastperformance and computeWIS): MAE, MSE, 95% coverage, WIS
%     2  per-horizon WIS and log-scale WIS agree with Python
%     3  50% and 95% coverage per horizon, and the summary
%     4  totals over blocks of 3 steps ('Aggregate', 3) agree with Python
%     5  the total over the whole horizon equals scoring the summed trajectories,
%        and is not the sum of the daily errors
%     6  relative WIS: 1 against itself; agrees with Python against a second
%        forecast; the summary is the ratio of the mean scores
%     7  a perfect forecast scores 0 with full coverage
%     8  unavailable leads make coverage undefined and leave earlier losses intact
%     9  the flat baseline can be scored, and quantdiffCompareForecasts stops with
%        a clear message for a forecast that has not been run
%
% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

global method1 %#ok<GVMIS>
savedMethod = method1;
restore = onCleanup(@() localRestore(savedMethod)); %#ok<NASGU>

z = linspace(-2.5, 2.5, 201);
mu = [10 12 15 20 26 36 45 3 70 90 115]';
draws = mu + 1.5 * sqrt(mu) * z;                       % 11 x 201
obs = [10 11 16 19 27 40 44 0 60 130 100]';
datalatest = [(0:10)' obs];
nCalib = 5; H = 6;
data1 = datalatest(1:nCalib, :);

refWIS  = [3.6856304347826 3.7995620562483 1.4964845204082 6.0911942901344 25.42049071071 8.4715965961241]';
refLog  = [0.10316519721458 0.08551683222549 0.59603937316506 0.089316254581027 0.23113149113873 0.075735002008038]';
refAgg3 = [8.0854439394036 17.025734492615]';
refAgg6 = 24.738697080082;
refBase = [3.6354608695652 3.221174759803 5.2705263693066 3.7912059084217 41.336392568568 4.934046801297]';
refRel  = 0.78735966731665;
tol = 1e-8;

results = cell(0, 3);
S = quantdiffForecastScores(draws, datalatest, nCalib, H);
P = S.perHorizon;

% 1 ---------------------------------------------------------------------------
[~, ~, ~, ~, ~, ~, MSEF, MAEF, PIF] = computeforecastperformance(data1, datalatest, draws, draws, H);
[~, WISF] = computeWIS(data1, datalatest, draws, H);
d1 = [max(abs(S.cumulative.MAE - MAEF(:, 2))), max(abs(S.cumulative.MSE - MSEF(:, 2))), ...
      max(abs(S.cumulative.coverage95 - PIF(:, 2))), max(abs(S.cumulative.WIS - WISF(:, 2)))];
results = localAdd(results, '1 running means = existing scores', all(d1 < 1e-9), sprintf('largest differences: %s', mat2str(d1, 3)));

% 2 ---------------------------------------------------------------------------
d2 = [max(abs(P.WIS - refWIS) ./ refWIS), max(abs(P.WIS_log - refLog) ./ refLog)];
results = localAdd(results, '2 per-horizon WIS vs Python', all(d2 < tol), ...
    sprintf('WIS = %s; largest relative differences %s', mat2str(P.WIS', 6), mat2str(d2, 3)));

% 3 ---------------------------------------------------------------------------
ok3 = isequal(P.cover50', [1 1 1 1 0 1]) && isequal(P.cover95', [1 1 1 1 0 1]) && isequal(P.observed', [40 44 0 60 130 100]) && ...
    max(abs(P.median' - [36 45 3 70 90 115])) < 1e-9 && S.summary.nScored == 6 && ...
    abs(S.summary.WIS - 8.1608264347346) < 1e-8 && abs(S.summary.coverage95 - 500 / 6) < 1e-9 && abs(S.summary.MAE - 73 / 6) < 1e-9;
results = localAdd(results, '3 coverage and summary', ok3, ...
    sprintf('cover95 = %s; mean WIS = %.8f; MAE = %.4f', mat2str(P.cover95'), S.summary.WIS, S.summary.MAE));

% 4 ---------------------------------------------------------------------------
S3 = quantdiffForecastScores(draws, datalatest, nCalib, H, 'Aggregate', 3);
ok4 = height(S3.perHorizon) == 2 && isequal(S3.perHorizon.observed', [84 290]) && max(abs(S3.perHorizon.median' - [84 275])) < 1e-9 && ...
    isequal(S3.perHorizon.step_from', [1 4]) && isequal(S3.perHorizon.step_to', [3 6]) && ...
    max(abs(S3.perHorizon.WIS - refAgg3) ./ refAgg3) < tol;
results = localAdd(results, '4 totals over blocks of 3', ok4, ...
    sprintf('observed = %s; WIS = %s', mat2str(S3.perHorizon.observed'), mat2str(S3.perHorizon.WIS', 8)));

% 5 ---------------------------------------------------------------------------
S6 = quantdiffForecastScores(draws, datalatest, nCalib, H, 'Aggregate', 6);
Sd = quantdiffForecastScores(sum(draws(nCalib + 1:end, :), 1), [0 374], 0, 1);
S4 = quantdiffForecastScores(draws, datalatest, nCalib, H, 'Aggregate', 4);     % incomplete second block is dropped
threw = false;
try
    quantdiffForecastScores(draws, datalatest, nCalib, H, 'Aggregate', 7);
catch ME
    threw = strcmp(ME.identifier, 'quantdiffForecastScores:aggregate');
end
ok5 = S6.perHorizon.observed == 374 && abs(S6.perHorizon.WIS - refAgg6) < tol * refAgg6 && ...
    abs(Sd.perHorizon.WIS - S6.perHorizon.WIS) < 1e-9 && abs(S6.perHorizon.abs_error - 15) < 1e-9 && abs(sum(P.abs_error) - 73) < 1e-9 && ...
    height(S4.perHorizon) == 1 && S4.perHorizon.observed == 144 && threw;
results = localAdd(results, '5 total over the horizon', ok5, ...
    sprintf('WIS of the total = %.8f; error of the total = %g, sum of daily errors = %g', S6.perHorizon.WIS, S6.perHorizon.abs_error, sum(P.abs_error)));

% 6 ---------------------------------------------------------------------------
Ssame = quantdiffForecastScores(draws, datalatest, nCalib, H, 'BaselineDraws', draws);
Sb = quantdiffForecastScores(draws, datalatest, nCalib, H, 'BaselineDraws', 0.8 * draws + 5);
ok6 = all(Ssame.perHorizon.relWIS == 1) && Ssame.summary.relWIS == 1 && ...
    max(abs(Sb.perHorizon.WIS_baseline - refBase) ./ refBase) < tol && abs(Sb.summary.relWIS - refRel) < tol && ...
    abs(Sb.summary.relWIS - mean(P.WIS) / mean(Sb.perHorizon.WIS_baseline)) < 1e-12;
results = localAdd(results, '6 relative WIS', ok6, sprintf('relative WIS = %.9f (Python %.9f)', Sb.summary.relWIS, refRel));

% 7 ---------------------------------------------------------------------------
yP = [5 0 120]';
Sp = quantdiffForecastScores(repmat(yP, 1, 50), [(0:2)' yP], 0, 3);
ok7 = all(Sp.perHorizon.WIS == 0) && all(Sp.perHorizon.WIS_log == 0) && Sp.summary.coverage50 == 100 && ...
    Sp.summary.coverage95 == 100 && Sp.summary.MAE == 0;
results = localAdd(results, '7 perfect forecast', ok7, sprintf('WIS = %s, coverage95 = %g', mat2str(Sp.perHorizon.WIS'), Sp.summary.coverage95));

% 8 ---------------------------------------------------------------------------
Sshort = quantdiffForecastScores(draws, datalatest(1:nCalib + 4, :), nCalib, H);
T8 = Sshort.perHorizon;
ok8 = all(isfinite(T8.WIS(1:4))) && all(isnan(T8.WIS(5:6))) && all(isnan(T8.WIS_log(5:6))) && all(isnan(T8.cover95(5:6))) && ...
    Sshort.summary.nScored == 4 && isnan(Sshort.summary.coverage95) && abs(Sshort.summary.WIS - mean(refWIS(1:4))) < 1e-8;
results = localAdd(results, '8 horizons beyond the data', ok8, sprintf('scored %d of %d; mean WIS = %.8f', Sshort.summary.nScored, H, Sshort.summary.WIS));

% 9 ---------------------------------------------------------------------------
baseDraws = baselineForecast(data1, H, 'flat_legacy', 400, 1);
Sf = quantdiffForecastScores(draws, datalatest, nCalib, H, 'BaselineDraws', baseDraws);
% Check the center of the antithetic pairs separately from the issued p=0.5.
baseSorted = sort(baseDraws(nCalib + 1:end, :), 2);
center = mean(baseSorted(:,200:201),2);
issued = qdfPredictiveQuantiles(baseDraws(nCalib + 1:end, :),0.5);
missingCaught = false;
try
    evalc('quantdiffCompareForecasts(@options_forecast_SEIR_flu1918_dist1_3, [46 7], 3, ''Save'', false)');
catch ME
    missingCaught = strcmp(ME.identifier, 'quantdiffCompareForecasts:missing');
end
badCaught = false;
try
    quantdiffCompareForecasts(@options_forecast_SEIR_flu1918_dist1_3, [1 17 3], 10);
catch ME
    badCaught = strcmp(ME.identifier, 'quantdiffCompareForecasts:windows');
end
ok9 = all(isfinite(Sf.perHorizon.WIS_baseline)) && all(Sf.perHorizon.WIS_baseline > 0) && ...
    max(abs(center - obs(nCalib))) < 1e-9 && isequal(issued,baseSorted(:,200)) && ...
    isfinite(Sf.summary.relWIS) && missingCaught && badCaught;
results = localAdd(results, '9 baseline and comparison checks', ok9, ...
    sprintf('antithetic center = %g, first issued median = %g, relative WIS = %.4f, errors caught: %d %d', ...
    center(1), issued(1), Sf.summary.relWIS, missingCaught, badCaught));

% Empirical forecasts are constructed directly at the target frequency.
cal = [1:65; 999 888 1:63]';
[point, samples, used] = qdfEmpiricalTargets(cal(:,2),17,7,7,200);
totals = sum(reshape(cal(3:end,2),7,[]),1)';
weekly = baselineForecast([(1:9)' totals],2);
ok10 = used == 1 && all(point == totals(end)) && isequal(samples,weekly(end-1:end,:));
[short, info] = baselineForecast([1 5;2 8;3 11],2,'flat',[],[],[],7);
ok10 = ok10 && all(info.point == 8) && all(all(isnan(short(4:5,:))));
results = localAdd(results, '10 empirical persistence', ok10, 'Origin-aligned totals and short-window fallback.');

fprintf('\n%d of %d checks passed.\n', sum(strcmp(results(:, 2), 'PASS')), size(results, 1));
end


function results = localAdd(results, name, ok, detail)
if ok, verdict = 'PASS'; else, verdict = 'FAIL'; end
fprintf('%-36s %s   %s\n', name, verdict, detail);
results(end+1, :) = {name, verdict, detail};
end

function localRestore(savedMethod)
global method1 %#ok<GVMIS>
method1 = savedMethod;
end
