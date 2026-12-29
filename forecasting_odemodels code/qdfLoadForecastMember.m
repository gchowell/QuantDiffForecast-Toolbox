function [F, status] = qdfLoadForecastMember(path, member, varargin)
% MATLAB warns for each absent name passed to load. Check the file first,
% then let each caller validate its required fields after provenance checks.
available = who('-file',path);
metadata = {'forecastConfig','data'};
F = struct();
if all(ismember(metadata,available))
    requested = varargin(ismember(varargin,available));
    F = load(path,metadata{:},requested{:});
end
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
if isfield(member,'series')
    qdfCheckSavedSeries(path,member.series,available);
end
status = qdfCheckBootstrapFile(path,member.config);
F = rmfield(F,{'forecastConfig','data'});
end
