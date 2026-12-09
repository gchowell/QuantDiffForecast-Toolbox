function F = qdfLoadForecastMember(path, member, varargin)
% Read the fields and their provenance from the same saved forecast.
F = load(path,'forecastConfig','data',varargin{:});
if ~isfield(F,'forecastConfig') || ~isfield(F,'data') || ...
        ~isfield(F.forecastConfig,'version') || F.forecastConfig.version ~= member.config.version
    error('QuantDiffForecast:unverifiedForecast', ...
        'Unverified forecast %s. Regenerate it with the current forecast runner.',path);
end
if ~isequaln(F.forecastConfig,member.config) || ~isequaln(F.data,member.data)
    error('QuantDiffForecast:forecastMismatch', ...
        ['The saved configuration or input data differ for %s. Give distinct configurations ' ...
         'distinct model.name values or regenerate the intended forecast.'],path);
end
F = rmfield(F,{'forecastConfig','data'});
end
