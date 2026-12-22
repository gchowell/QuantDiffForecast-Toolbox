function fname = qdf_forecast_matname(cadfilename1, modelname, fit_index, fixI0, method1, dist1, tstart, tend, windowsize, horizon, position)
%QDF_FORECAST_MATNAME  Name of the per-window forecast .mat written by the runners.
%
%   fname = qdf_forecast_matname(cad, model.name, vars, params.fixI0, ...
%       method1, dist1, tstart, tend, windowsize, horizon, position)
%
%   position is the one-based observation column after time.
%   The legacy ten-argument form accepts a single numeric state index.
%
% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

if isstruct(fit_index)
    if nargin < 11
        error('QuantDiffForecast:InvalidSeriesPosition','Supply the observed series position.');
    end
    series = qdfSeriesInfo(fit_index,position);
    token = series.token;
else
    if nargin ~= 10 || ~isnumeric(fit_index) || ~isscalar(fit_index) || ~isreal(fit_index) || ...
            ~isfinite(fit_index) || fit_index<1 || fit_index~=fix(fit_index)
        error('QuantDiffForecast:InvalidFitIndices', ...
            'Use a scalar state index for one series or pass vars and an observation position.');
    end
    token = sprintf('-fit_index-%d',fit_index);
end
cadfilename1 = char(cadfilename1);
if ~endsWith(cadfilename1, '.txt', 'IgnoreCase', true)
    cadfilename1 = [cadfilename1 '.txt'];
end
fname = strcat('Forecast-ODEModel-', cadfilename1, ...
    '-model_name-', char(modelname), ...
    token, ...
    '-fixI0-', num2str(fixI0), ...
    '-method-', num2str(method1), ...
    '-dist-', num2str(dist1), ...
    '-tstart-', num2str(tstart), ...
    '-tend-', num2str(tend), ...
    '-calibrationperiod-', num2str(windowsize), ...
    '-forecastingperiod-', num2str(horizon), '.mat');
end
