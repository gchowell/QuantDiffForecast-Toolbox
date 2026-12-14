function S = quantdiffForecastScores(draws, datalatest, nCalib, horizon, varargin)
%QUANTDIFFFORECASTSCORES  Scores of a forecast for every horizon on its own.
%
%   S = quantdiffForecastScores(draws, datalatest, nCalib, horizon)
%   S = quantdiffForecastScores(..., 'Aggregate', 7)
%   S = quantdiffForecastScores(..., 'BaselineDraws', baseDraws)
%
%   draws       (nCalib + horizon) x M matrix of predictive draws, laid out like
%               forecast2 in the runners: calibration rows first, one column per
%               trajectory (bootstrap curve plus observation noise)
%   datalatest  observed series, [time value], starting at the first
%               calibration row (as saved by the runners)
%   nCalib      number of calibration rows
%   horizon     number of forecast steps
%
%   'Aggregate'      k (default 1). With k > 1 the target is the TOTAL over
%                    blocks of k consecutive forecast steps (k = 7 turns daily
%                    counts into weekly totals): every trajectory is summed
%                    over each block before scoring, and so are the
%                    observations. A trailing incomplete block is dropped.
%   'BaselineTargetDraws'  empirical marginals already on the target scale, one row per block.
%   'BaselineDraws'  joint trajectories of a reference forecast in the same layout (for
%                    example from the trend baseline); adds its WIS and the
%                    relative WIS to the output
%
%   Output S (struct)
%     S.perHorizon  table, one row per horizon (or block), each scored on its own:
%                     horizon, step_from, step_to   forecast steps covered
%                     time_from, time_to            their time labels (NaN beyond the data)
%                     observed, median              observation and predictive median
%                     abs_error, sq_error           of the median
%                     cover50, cover95              1 if the observation is inside the
%                                                   50% / 95% prediction interval, else 0
%                     WIS                           weighted interval score
%                     WIS_log                       WIS of log(x + 1): errors are relative,
%                                                   so the largest counts do not dominate
%                     WIS_baseline, relWIS          with 'BaselineDraws': the baseline's WIS
%                                                   and WIS ./ WIS_baseline
%     S.cumulative  table, row h = mean over horizons 1..h of the rows above
%                   (MAE, MSE, coverage50, coverage95 in percent, WIS, WIS_log).
%                   With 'Aggregate' 1 the MAE, MSE, coverage95 and WIS columns are
%                   the values of the 'performance-forecasting' files written by
%                   the runners (computeforecastperformance and computeWIS).
%     S.summary     coverage50 and coverage95 require all forecast blocks.
%                   nScored counts scored blocks. The loss summaries are
%                   means over scored blocks for MAE, MSE, RMSE, WIS, WIS_log and, with a
%                   baseline, WIS_baseline and relWIS = mean(WIS)/mean(WIS_baseline)
%
%   Definitions (identical to computeWIS and computeforecastperformance)
%     point forecast  the issued median, set to zero when negative
%     interval        quantiles of the draws, set to zero when negative
%     WIS             (1/(K + 1/2)) * ( 0.5*|y - median| + sum_k (alpha_k/2) * IS_k ),
%                     alpha = [0.02 0.05 0.1:0.1:0.9], K = 11
%   Missing targets give NaN at that lead and in subsequent running scores.
%   Later observed leads retain individual scores. The full-horizon coverage
%   is unavailable until every target is scored.
%
% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

p = inputParser;
p.addParameter('Aggregate', 1);
p.addParameter('BaselineDraws', []);
p.addParameter('BaselineTargetDraws', []);
p.parse(varargin{:});
k = p.Results.Aggregate;
baseDraws = p.Results.BaselineDraws;
targetDraws = p.Results.BaselineTargetDraws;

if ~isnumeric(draws) || ~ismatrix(draws) || isempty(draws) || ~isreal(draws)
    error('quantdiffForecastScores:draws', 'draws must be a real numeric matrix, one column per trajectory.');
end
if ~isscalar(nCalib) || nCalib < 0 || nCalib ~= fix(nCalib) || ~isscalar(horizon) || horizon < 1 || horizon ~= fix(horizon)
    error('quantdiffForecastScores:sizes', 'nCalib must be a nonnegative integer and horizon a positive integer.');
end
if size(draws, 1) < nCalib + horizon
    error('quantdiffForecastScores:rows', ...
        'draws has %d rows; %d calibration rows + %d forecast steps are needed.', size(draws, 1), nCalib, horizon);
end
if ~isscalar(k) || k < 1 || k ~= fix(k)
    error('quantdiffForecastScores:aggregate', '''Aggregate'' must be a positive integer.');
end
if size(datalatest, 2) < 2
    error('quantdiffForecastScores:data', 'datalatest must be [time value].');
end
nB = floor(horizon / k);                       % horizons (blocks) that are scored
if nB < 1
    error('quantdiffForecastScores:aggregate', ...
        '''Aggregate'' = %d is longer than the horizon (%d steps).', k, horizon);
end
if ~isempty(baseDraws) && size(baseDraws, 1) < nCalib + horizon
    error('quantdiffForecastScores:baseline', ...
        'BaselineDraws has %d rows; %d are needed.', size(baseDraws, 1), nCalib + horizon);
end

% Forecast-period draws, summed over blocks of k steps.
D = localAggregate(draws(nCalib + (1:nB * k), :), k, nB);

% Observations summed over the same blocks (NaN where the data end).
nObs = size(datalatest, 1);
truth = qdfForecastTruth(datalatest,nCalib,nB*k);
y = sum(reshape(truth,k,nB),1)';
tFrom = nan(nB, 1); tTo = nan(nB, 1);
stepFrom = ((0:nB - 1) * k + 1)';
stepTo = stepFrom + k - 1;
for b = 1:nB
    rows = nCalib + (stepFrom(b):stepTo(b));
    if rows(1) <= nObs, tFrom(b) = datalatest(rows(1), 1); end
    if rows(end) <= nObs
        tTo(b) = datalatest(rows(end), 1);
    end
end

[wis, med, c50, c95] = localScore(D, y);
wisLog = localScore(log1p(max(D, 0)), log1p(max(y, 0)));

absErr = abs(y - med);
sqErr = (y - med) .^ 2;
scored = isfinite(y) & isfinite(med);
c50(~scored) = NaN; c95(~scored) = NaN;
wisLog(~scored) = NaN;                         % max(NaN, 0) is 0 in MATLAB, so set these explicitly

S.perHorizon = table((1:nB)', stepFrom, stepTo, tFrom, tTo, y, med, absErr, sqErr, c50, c95, wis, wisLog, ...
    'VariableNames', {'horizon', 'step_from', 'step_to', 'time_from', 'time_to', 'observed', 'median', ...
    'abs_error', 'sq_error', 'cover50', 'cover95', 'WIS', 'WIS_log'});

if ~isempty(targetDraws) && (~isempty(baseDraws) || size(targetDraws,1) ~= nB)
    error('quantdiffForecastScores:baseline','Supply joint trajectories or one row of marginal samples per scored target.');
end
if ~isempty(baseDraws)
    targetDraws = localAggregate(baseDraws(nCalib + (1:nB * k), :), k, nB);
end
hasBase = ~isempty(targetDraws);
if hasBase
    wisBase = localScore(targetDraws, y);
    S.perHorizon.WIS_baseline = wisBase;
    S.perHorizon.relWIS = wis ./ wisBase;
    S.perHorizon.relWIS(wisBase <= 0) = NaN;
end

% Running means over horizons 1..h (the convention of the runners' files).
h = (1:nB)';
S.cumulative = table(h, cumsum(absErr) ./ h, cumsum(sqErr) ./ h, 100 * cumsum(c50) ./ h, 100 * cumsum(c95) ./ h, ...
    cumsum(wis) ./ h, cumsum(wisLog) ./ h, ...
    'VariableNames', {'horizon', 'MAE', 'MSE', 'coverage50', 'coverage95', 'WIS', 'WIS_log'});

S.perHorizon = addLeadScoreColumns(S.perHorizon,[absErr sqErr 100*c95 wis], ...
    [S.cumulative.MAE S.cumulative.MSE S.cumulative.coverage95 S.cumulative.WIS]);
if hasBase
    S.perHorizon.WIS_baseline_at_lead = wisBase;
    S.perHorizon.WIS_baseline_through_lead = cumsum(wisBase)./h;
end

% Coverage needs all blocks. Loss summaries retain their scored-target definition.
S.summary = struct('nScored', nnz(scored), 'MAE', mean(absErr(scored)), 'MSE', mean(sqErr(scored)), ...
    'RMSE', sqrt(mean(sqErr(scored))), 'coverage50', 100 * mean(c50), 'coverage95', 100 * mean(c95), ...
    'WIS', mean(wis(scored)), 'WIS_log', mean(wisLog(scored)));
if hasBase
    both = scored & isfinite(wisBase);
    S.summary.WIS_baseline = mean(wisBase(both));
    S.summary.relWIS = NaN;
    if S.summary.WIS_baseline > 0
        S.summary.relWIS = mean(wis(both)) / S.summary.WIS_baseline;
    end
end
end


% <============================================================================>
% < Sum every trajectory over blocks of k consecutive rows                    ==>
% <============================================================================>
function A = localAggregate(F, k, nB)
M = size(F, 2);
if k == 1
    A = F;
else
    A = reshape(sum(reshape(F, k, nB, M), 1), nB, M);
end
end


% <============================================================================>
% < WIS, median and interval coverage of each row of D against y              ==>
% <============================================================================>
function [wis, med, c50, c95] = localScore(D, y)
[issued,~,levels] = computeQuantiles(y(:),D,0);
wis = wisFromQuantiles(issued,y,levels);
med = issued(:,12);
c50 = qdfIntervalHits(y,issued(:,7),issued(:,17));
c95 = qdfIntervalHits(y,issued(:,2),issued(:,22));
end
