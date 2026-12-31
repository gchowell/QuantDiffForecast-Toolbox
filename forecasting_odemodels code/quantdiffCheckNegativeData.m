function quantdiffCheckNegativeData(method1, data, rows, caller, fixI0, horizon, rowOffset)
%QUANTDIFFCHECKNEGATIVEDATA Validate count inputs before fitting or aggregation.
% ROWS covers the union of consecutive calibration windows. Only the first
% row can be exclusively a fixed state. Later starts occur as informative
% counts in the preceding window. The next HORIZON rows, if present, are
% target-only and may contain pending NaNs. ROWOFFSET restores source row
% numbers when reading saved forecasts. Keep the original four-input API.
if ~any(method1 == [1 3 4 5]), return; end
if nargin < 4 || isempty(caller), caller = 'QuantDiffForecast'; end
if nargin < 5, fixI0 = false; end
if nargin < 6, horizon = 0; end
if nargin < 7, rowOffset = 0; end

rows = rows(:);
rows = rows(rows >= 1 & rows <= size(data, 1) & rows == fix(rows));
if isempty(rows), return; end
last = max(rows);
rows = [rows; (last+1:min(last+horizon,size(data,1)))'];
vals = data(rows, 2:end);
fractional = vals ~= floor(vals);
if fixI0, fractional(1,:) = false; end
bad = ~isfinite(vals) | vals < 0 | fractional;
bad(rows>last,:) = bad(rows>last,:) & ~isnan(vals(rows>last,:));
[rr,cc] = find(bad);
if isempty(rr), return; end

[~, order] = sortrows([rows(rr) cc]);
rr = rr(order); cc = cc(order);
nBad = numel(rr);
nShow = min(nBad,10);
lines = cell(1,nShow);
for k = 1:nShow
    r = rows(rr(k));
    lines{k} = sprintf('  row %d (time %g), series %d: %.17g', ...
        r + rowOffset, data(r,1), cc(k), vals(rr(k),cc(k)));
end
if nBad > nShow, lines{end+1} = sprintf('  ... and %d more',nBad-nShow); end
id = 'QuantDiffForecast:InvalidCount';
if any(vals(bad) < 0), id = 'QuantDiffForecast:NegativeCounts'; end
error(id, ['%s: method %d requires finite nonnegative integer observations. ' ...
    'Fixed initial states must be finite and nonnegative. ' ...
    'Only pending forecast targets may be NaN.\n%s'], ...
    caller, method1, strjoin(lines, sprintf('\n')));
end
