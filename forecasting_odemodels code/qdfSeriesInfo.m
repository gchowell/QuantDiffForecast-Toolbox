function info = qdfSeriesInfo(vars,position,includePosition)
%QDFSERIESINFO Resolve a one-based observation position to its state and flag.
% token identifies a single-model output. suffix disambiguates comparisons
% and ensembles, whose historical single-series filenames contain no index.
% For a mixed group, includePosition also tags a single-series first member.
if nargin < 3, includePosition = false; end
vars = qdfValidateSeries(vars);
n = numel(vars.fit_index);
if ~isnumeric(position) || ~isreal(position) || ~isscalar(position) || ...
        ~isfinite(position) || position~=fix(position) || position<1 || position>n
    error('QuantDiffForecast:InvalidSeriesPosition', ...
        'FitIndex must be a one-based observation position from 1 through %d.',n);
end
info.position = double(position);
info.fit_index = vars.fit_index(position);
info.fit_diff = vars.fit_diff(position);
info.mapping = [vars.fit_index; vars.fit_diff];
if n == 1 && ~includePosition
    info.token = sprintf('-fit_index-%d',info.fit_index);
    info.suffix = '';
else
    info.token = sprintf('-series-%d-fit_index-%d-fit_diff-%d', ...
        info.position,info.fit_index,info.fit_diff);
    info.suffix = info.token;
end
end
