function keep = qdfInformativeRows(n, nSeries, fixI0)
% Stacked series each occupy one contiguous block of observation times.
if nSeries < 1 || mod(n,nSeries) ~= 0
    error('QuantDiffForecast:series','Observations must form equal-length series.');
end
keep = true(n,1);
if ~isempty(fixI0) && fixI0 && n > 0
    keep(1:n/nSeries:end) = false;
end
end
