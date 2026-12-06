function [point,samples,window] = qdfEmpiricalTargets(y,horizon,window,aggregate,nSamples)
% Empirical persistence at the scoring frequency. Blocks end at the origin.
validateattributes(horizon,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(window,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(aggregate,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(nSamples,{'numeric'},{'scalar','integer','positive','finite'});
y = double(y(:));
if isempty(y) || any(~isfinite(y)), error('QuantDiffForecast:Baseline','Calibration values must be nonempty and finite.'); end
if aggregate > 1
    y = sum(reshape(y(1+mod(numel(y),aggregate):end),aggregate,[]),1)';
    window = 1;
end
window = min(window,numel(y));
nLeads = floor(horizon/aggregate);
samples = nan(nLeads,nSamples);
point = nan(nLeads,1);
if window == 0, return; end
totals = cumsum([0;y]);
means = (totals(1+window:end)-totals(1:end-window))/window;
point(:) = mean(y(end-window+1:end));
probabilities = ((1:nSamples)-0.5)/nSamples;
offsets = [];
for h = 1:nLeads
    nErrors = numel(means)-h;
    if nErrors >= 5
        errors = y(window+h:end)-means(1:nErrors);
        ordered = sort([errors;-errors]);
        % Hazen interpolation with the arithmetic used by the other toolboxes.
        n = numel(ordered);
        position = min(max(probabilities*n+0.5,1),n);
        lower = floor(position);
        upper = min(lower+1,n);
        weight = position-lower;
        offsets = ordered(lower)'.*(1-weight)+ordered(upper)'.*weight;
    end
    if ~isempty(offsets)
        samples(h,:) = max(0,point(h)+offsets(:)');
    end
end
end
