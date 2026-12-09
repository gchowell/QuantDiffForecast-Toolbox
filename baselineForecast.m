function [draws, info] = baselineForecast(data1, horizon, type, Ndraws, seed, k, window)
%BASELINEFORECAST  Parameter-free reference forecasts for relative scoring.
%
%   [draws, info] = baselineForecast(data1, horizon, type, Ndraws, seed, k, window)
%
%   data1    calibration data, [time y] (n x 2; extra columns ignored)
%   horizon  number of steps ahead
%   flat: trailing mean and symmetric historical errors at each lead (default
%   200 deterministic samples). window is the seventh input. Set it to 7 for
%   daily counts, 1 for weekly or annual counts. info.point remains available
%   when history is too short to estimate intervals.
%   flat_legacy: last observation plus resampled one-step increments.
%   trend: log-linear extrapolation over k observations. Both simulated modes
%   default to 6000 draws. Rows 1:n contain the calibration observations.

% Author: Gerardo Chowell

if nargin < 3 || isempty(type), type = 'flat'; end
if nargin < 5 || isempty(seed), seed = 1; end
if nargin < 7 || isempty(window), window = 1; end
if strcmpi(type,'flat')
    if nargin < 4 || isempty(Ndraws), Ndraws = 200; end
    y = data1(:,2);
    [point, samples, used] = qdfEmpiricalTargets(y,horizon,window,1,Ndraws);
    draws = [repmat(y,1,Ndraws); samples];
    info = struct('type','flat','lastValue',y(end),'nDiffs',numel(y)-1,'k',[],'slope',NaN, ...
        'Ndraws',Ndraws,'seed',seed,'point',point,'window',used);
    return
end
if nargin < 4 || isempty(Ndraws), Ndraws = 6000; end
if nargin < 6, k = []; end

y = double(data1(:, 2)); y = y(:);
n = numel(y);
if n < 3
    error('baselineForecast:data', 'At least 3 calibration points are needed (got %d).', n);
end
if ~isscalar(horizon) || horizon < 1 || horizon ~= fix(horizon)
    error('baselineForecast:horizon', 'horizon must be a positive integer.');
end
if any(~isfinite(y))
    error('baselineForecast:data', 'Calibration data must be finite.');
end
Ndraws = 2 * ceil(Ndraws / 2);            % even, for antithetic pairs
half = Ndraws / 2;
if exist('OCTAVE_VERSION','builtin')
    previousRng = rng;
    restoreRng = onCleanup(@() rng(previousRng)); %#ok<NASGU>
    rng(seed,'twister');
    sampleIndex = @(n) randi(n,horizon,half);
else
    rs = RandStream('mt19937ar', 'Seed', seed);
    sampleIndex = @(n) randi(rs,n,horizon,half);
end

info = struct('type', type, 'lastValue', y(end), 'nDiffs', n - 1, 'k', [], 'slope', NaN, ...
              'Ndraws', Ndraws, 'seed', seed);

switch lower(type)
    case 'flat_legacy'
        d = diff(y);
        sym = [d; -d];                                             % symmetrised increments
        idx = sampleIndex(numel(sym));                % horizon x half
        % sym(idx) follows sym's orientation when idx is a vector (horizon == 1),
        % so reshape BEFORE the cumulative sum; otherwise the sum would run across
        % draws instead of across horizons.
        paths = cumsum(reshape(sym(idx), horizon, half), 1);       % sum of h increments
        fore = y(end) + [paths, -paths];                           % antithetic: exactly symmetric
    case 'trend'
        if isempty(k), k = min(7, n); end
        k = max(3, min(k, n));
        info.k = k;
        t = (1:n)'; tk = t(end-k+1:end); lk = log(y(end-k+1:end) + 1);
        X = [ones(k, 1) tk];
        coef = X \ lk;                                             % least squares on log(y+1)
        b = coef(2); info.slope = b;
        mlog = coef(1) + b * (n + (1:horizon)');                   % extrapolated log level
        dl = diff(log(y + 1)) - b;                                 % detrended log increments
        sym = [dl; -dl];
        idx = sampleIndex(numel(sym));
        paths = cumsum(reshape(sym(idx), horizon, half), 1);       % see note in the 'flat' branch
        fore = exp(mlog + [paths, -paths]) - 1;
    otherwise
        error('baselineForecast:type', 'type must be ''flat'', ''flat_legacy'' or ''trend'' (got ''%s'').', type);
end

fore = max(fore, 0);
draws = [repmat(y, 1, Ndraws); fore];                              % (n+horizon) x Ndraws
end
