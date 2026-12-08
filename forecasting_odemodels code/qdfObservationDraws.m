function draws = qdfObservationDraws(means, M, dist1, factor1, d, nSeries, firstObserved)
% Draw M observation curves. Each series occupies a contiguous time block.
% Pass [] to sample the first point from its fitted mean, or one observed
% value per series to condition all M replicates on those observations.
means = reshape(means, [], nSeries);
nTime = size(means, 1);
draws = zeros(numel(means), M);
for s = 1:nSeries
    cumulative = cumsum(means(:, s));
    if isempty(firstObserved)
        % AddErrorStructure samples increments after the initial level.
        block = AddErrorStructure([0; cumulative], M, dist1, factor1, d);
        block = block(2:end, :);
    else
        block = AddErrorStructure(cumulative, M, dist1, factor1, d);
        block(1, :) = firstObserved(s);
    end
    rows = (s-1)*nTime + (1:nTime);
    draws(rows, :) = block;
end
end
