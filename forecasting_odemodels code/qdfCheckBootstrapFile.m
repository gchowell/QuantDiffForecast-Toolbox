function s = qdfCheckBootstrapFile(path,expected,report)
%QDFCHECKBOOTSTRAPFILE Verify a saved fit, forecast or recovery replicate.
% A failed rerun leaves the last issued MAT untouched. Its failure record
% blocks reuse until a successful runner clears that record.
if nargin < 2, expected = []; end
if nargin < 3, report = true; end
[folder,name,ext] = fileparts(path);
failure = fullfile(folder,['BootstrapAudit-' regexprep(name,'^Forecast-','') ext]);
if isfile(failure)
    error('QuantDiffForecast:BootstrapFailed', ...
        'A failed run supersedes %s. Check %s and rerun before reuse.',path,failure);
end
info = whos('-file',path);
names = {info.name};
fields = {'forecastConfig','bootstrapStatus','bootstrapAccepted'};
if ~all(ismember(fields,names))
    error('QuantDiffForecast:UnverifiedBootstrap', ...
        'Missing bootstrap audit in %s. Regenerate it with the current runner.',path);
end
R = load(path,fields{:});
cfg = R.forecastConfig;
if ~isfield(cfg,'version') || cfg.version ~= 3 || (~isempty(expected) && ~isequaln(cfg,expected))
    error('QuantDiffForecast:forecastMismatch', ...
        'Old or mismatched bootstrap configuration in %s. Regenerate the result.',path);
end
if isempty(R.bootstrapStatus) || ~islogical(R.bootstrapAccepted) || ...
        ~isequal(size(R.bootstrapAccepted),[numel(R.bootstrapStatus),cfg.bootstrap])
    error('QuantDiffForecast:UnverifiedBootstrap','Invalid acceptance mask in %s.',path);
end
for k = 1:numel(R.bootstrapStatus)
    s = R.bootstrapStatus(k);
    if strcmp(s.status,'FAIL')
        error('QuantDiffForecast:BootstrapFailed','Cannot reuse a failed bootstrap in %s.',path);
    end
    validated = qdfBootstrapStatus(s.window,cfg.bootstrap,s.accepted,s.retried,s.recovered, ...
        s.originalConverged,cfg.params);
    if nnz(R.bootstrapAccepted(k,:)) ~= s.accepted || ~isequaln(s,validated)
        error('QuantDiffForecast:UnverifiedBootstrap','Inconsistent bootstrap audit in %s.',path);
    end
end
% Each forecast MAT contains one window. Recovery tables and PII read row one.
s = R.bootstrapStatus(1);
origin = regexp(name,'-tstart-([0-9]+)-tend-[0-9]+-calibrationperiod-[0-9]+-forecastingperiod-[0-9]+$','tokens','once');
if startsWith(name,'Forecast-') && (numel(R.bootstrapStatus) ~= 1 || ...
        (~isempty(origin) && str2double(origin{1}) ~= s.window))
    error('QuantDiffForecast:UnverifiedBootstrap','Mismatched bootstrap window in %s.',path);
end
% Rejected refits have already been removed by the runner. Reapplying the
% original mask to these compact arrays would discard valid draws.
for j = 1:numel(info)
    switch names{j}
        case {'forecast2','forecast_model12'}
            correct = info(j).size(2) == s.predictiveDraws;
        case {'forecast1','forecast_model1','fit1','fit_model1','f_model1_sims','Ys'}
            correct = info(j).size(2) == s.accepted;
        case 'Phatss_model1'
            correct = info(j).size(1) == s.accepted;
        otherwise
            continue
    end
    if ~correct
        error('QuantDiffForecast:UnverifiedBootstrap', ...
            '%s in %s does not match the accepted bootstrap count.',names{j},path);
    end
end
if report && ~strcmp(s.status,'PASS')
    warning('QuantDiffForecast:BootstrapReuse', ...
        '%s in %s. Using %d of %d refits (%d predictive draws).', ...
        s.status,path,s.accepted,s.requested,s.predictiveDraws);
end
end
