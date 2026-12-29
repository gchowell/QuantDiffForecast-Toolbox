function s = qdfBootstrapStatus(window, requested, accepted, retried, recovered, originalConverged, params)
%QDFBOOTSTRAPSTATUS Classify a single calibration window, never a pooled run.
% Counts refer to distinct simulated datasets, not optimizer calls. Retries
% reuse their original dataset. The acceptance threshold is an operational
% safeguard and does not guarantee nominal statistical coverage.
if nargin < 7, params = struct(); end
minimum = threshold(params,'bootstrapMinAcceptance',0.95);
review = threshold(params,'bootstrapReviewThreshold',0.99);
if minimum > review
    error('QuantDiffForecast:BootstrapThreshold', ...
        'bootstrapMinAcceptance must not exceed bootstrapReviewThreshold.');
end
counts = [requested,accepted,retried,recovered];
if numel(counts) ~= 4 || ~isreal(counts) || any(~isfinite(counts)) || ...
        any(counts ~= floor(counts)) || any(counts < 0) || requested < 1 || ...
        accepted > requested || retried > requested || recovered > min(accepted,retried) || ...
        accepted - recovered + retried > requested
    error('QuantDiffForecast:BootstrapCounts','Invalid bootstrap dataset counts.');
end
rate = accepted/requested;
if ~originalConverged || accepted == 0 || rate < minimum
    label = 'FAIL';
elseif accepted == requested
    label = 'PASS';
elseif rate >= review
    label = 'PASS WITH WARNING';
else
    label = 'REVIEW';
end
s = struct('window',window,'requested',requested,'initiallyAccepted',accepted-recovered, ...
    'retried',retried,'recovered',recovered,'accepted',accepted,'unresolved',requested-accepted, ...
    'acceptanceRate',rate,'predictiveDraws',20*accepted*~strcmp(label,'FAIL'), ...
    'originalConverged',logical(originalConverged),'minAcceptance',minimum, ...
    'reviewThreshold',review,'status',label);
end

function value = threshold(params,name,fallback)
value = fallback;
if isfield(params,name) && ~isempty(params.(name)), value = params.(name); end
if ~isnumeric(value) || ~isreal(value) || ~isscalar(value) || ...
        ~isfinite(value) || value <= 0 || value > 1
    error('QuantDiffForecast:BootstrapThreshold','params.%s must be in (0,1].',name);
end
end
