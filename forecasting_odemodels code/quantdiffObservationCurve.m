function curve = quantdiffObservationCurve(states, vars)
%QUANTDIFFOBSERVATIONCURVE Preserve the toolbox's observation transformation.
% Stack complete time series in vars.fit_index order. For fit_diff==1 retain
% abs([initial cumulative state; diff(cumulative state)]), without DT division.
% This helper does not change the observation model or the seed convention.

if ~isnumeric(states) || ~ismatrix(states) || isempty(states) || ...
        ~isreal(states) || any(~isfinite(states(:)))
    error('QuantDiffForecast:InvalidTrajectory', ...
        'Observation extraction requires finite, real, nonempty states.');
end
vars = qdfValidateSeries(vars,size(states,2));
idx = vars.fit_index;
n = size(states,1);
curve = zeros(n*numel(idx),1);
for j = 1:numel(idx)
    values = states(:,idx(j));
    if vars.fit_diff(j) == 1
        values = abs([values(1); diff(values)]);
    end
    curve((j-1)*n + (1:n)) = values;
end
end
