function [adj, info] = quantdiffAICcCountAdjustment(method1, ydata, nSeries, fixI0, alpha, d)
% Restore the data-only constants for the observations scored during fitting.
% alpha and d remain optional arguments for compatibility with existing callers.
keep = qdfInformativeRows(numel(ydata), nSeries, fixI0);
adj = 0;
if any(method1 == [1 3 4 5])
    if any(~isfinite(ydata(:))) || any(ydata(:)<0) || any(ydata(keep)~=floor(ydata(keep)))
        error('QuantDiffForecast:InvalidCount','Invalid count for AICc.');
    end
    adj = sum(gammaln(double(ydata(keep)) + 1));
end
info = struct('logFactorialTerm',adj,'firstPointTerm',0,'nInformative',nnz(keep));
end
