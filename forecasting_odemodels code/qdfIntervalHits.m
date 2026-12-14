function hits = qdfIntervalHits(observed,lower,upper)
%QDFINTERVALHITS  Inclusive coverage indicators, NaN for unavailable targets.
% A regular mean or cumulative sum propagates missing scores through a horizon.
hits = double(observed >= lower & observed <= upper);
hits(~isfinite(observed) | ~isfinite(lower) | ~isfinite(upper)) = NaN;
end
