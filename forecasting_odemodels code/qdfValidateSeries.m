function vars = qdfValidateSeries(vars,nStates)
%QDFVALIDATESERIES Validate observation mappings before fitting or reuse.
% A fitted state has one initial value. Mapping two observations to the
% same state would silently overwrite the first initial value.
if nargin < 2
    nStates = numel(vars.initial);
end
if ~isfield(vars,'fit_index') || ~isnumeric(vars.fit_index) || ...
        ~isreal(vars.fit_index) || ~isvector(vars.fit_index) || isempty(vars.fit_index)
    error('QuantDiffForecast:InvalidFitIndices', ...
        'vars.fit_index must be a nonempty vector of one-based state indices.');
end
idx = double(vars.fit_index(:)');
if any(~isfinite(idx) | idx ~= fix(idx) | idx < 1 | idx > nStates)
    error('QuantDiffForecast:InvalidFitIndices', ...
        'Each vars.fit_index entry must be an integer from 1 through %d.',nStates);
end
if numel(idx)>1 && numel(unique(idx))~=numel(idx)
    error('QuantDiffForecast:DuplicateFitIndex', ...
        'Each observed series must map to a distinct state in vars.fit_index.');
end
if ~isfield(vars,'fit_diff') || ~(isnumeric(vars.fit_diff) || islogical(vars.fit_diff)) || ...
        ~isreal(vars.fit_diff) || ~isvector(vars.fit_diff) || ...
        numel(vars.fit_diff)~=numel(idx) || any(vars.fit_diff(:)~=0 & vars.fit_diff(:)~=1)
    error('QuantDiffForecast:InvalidFitDiff', ...
        'Supply one vars.fit_diff flag per series, 0 for a level or 1 for increments.');
end
vars.fit_index = idx;
vars.fit_diff = double(vars.fit_diff(:)');
end
