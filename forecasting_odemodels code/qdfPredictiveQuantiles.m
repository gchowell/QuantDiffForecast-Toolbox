function q = qdfPredictiveQuantiles(draws, probs, clampNonneg)
%QDFPREDICTIVEQUANTILES  Inverse empirical CDF, one row per target.
% For n equally weighted draws the first CDF crossing of p is rank ceil(n*p).
% At an exact step take the lower value, as in qdfWeightedEmpiricalQuantiles.
% The issued observation forecast is nonnegative. Pass false for raw values,
% e.g. the diagnostic median of noise-free trajectories.
if nargin < 3, clampNonneg = true; end
p = double(probs(:).');
if any(~isfinite(p) | p < 0 | p > 1)
    error('QuantDiffForecast:Probabilities','Quantile levels must be in [0,1].');
end
n = size(draws,2);
if n == 0
    q = nan(size(draws,1),numel(p));
    return
end

% Allow four units of roundoff, matching the weighted CDF at exact steps.
ranks = max(1,min(n,ceil(n*(p - 4*eps(p)))));
ordered = sort(double(draws),2);
q = ordered(:,ranks);
if clampNonneg, q(q < 0) = 0; end
% Unavailable baseline targets must remain missing at every probability.
q(any(~isfinite(draws),2),:) = NaN;
end
