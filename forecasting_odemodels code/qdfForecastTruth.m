function truth = qdfForecastTruth(data,nCalib,horizon)
%QDFFORECASTTRUTH  One observed value per requested lead, NaN if unavailable.
% Use the calibration endpoint to check that later rows occupy their stated
% positions on the unit time grid. Rows beyond this horizon are irrelevant.
if size(data,1) < nCalib
    error('QuantDiffForecast:MissingCalibration','Missing calibration rows.');
end
truth = nan(horizon,1);
n = min(horizon,size(data,1)-nCalib);
if n == 0, return; end
times = data(max(1,nCalib):nCalib+n,1);
if any(~isfinite(times)) || any(abs(diff(times)-1) > 1e-9)
    error('QuantDiffForecast:ForecastTimes', ...
        ['Forecast times must be consecutive unit steps. ' ...
         'Keep each missing target row and use NaN for its value.']);
end
truth(1:n) = data(nCalib+(1:n),2);
truth(~isfinite(truth)) = NaN;
end
