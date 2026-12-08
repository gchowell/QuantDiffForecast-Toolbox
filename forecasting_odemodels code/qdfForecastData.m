function forecastdata = qdfForecastData(targetTimes, observed, predictions)
% Align observations to the forecast grid, leaving unavailable outcomes missing.
targetTimes = targetTimes(:);
values = nan(numel(targetTimes), 1);
nObserved = min(numel(observed), numel(targetTimes));
values(1:nObserved) = observed(1:nObserved);
forecastdata = [targetTimes, values, predictions];
end
