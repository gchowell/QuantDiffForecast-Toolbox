function q = qdfWeightedEmpiricalQuantiles(values, sampleWeights, probs)
% Generalized-inverse quantiles of a weighted empirical distribution.

    values = double(values(:));
    sampleWeights = double(sampleWeights(:));

    % A single member (or any uniform pool) has exactly the same ranks as
    % its individual forecast, including boundary probabilities and ties.
    if all(sampleWeights == sampleWeights(1))
        q = qdfPredictiveQuantiles(values.', probs, false);
        return
    end

    [sortedValues, order] = sort(values, 'ascend');
    % Pairwise prefix sums reduce roundoff at empirical-CDF boundaries.
    cumulativeWeights = sampleWeights(order);
    stride = 1;
    while stride < numel(cumulativeWeights)
        cumulativeWeights(1+stride:end) = cumulativeWeights(1+stride:end) + cumulativeWeights(1:end-stride);
        stride = 2*stride;
    end
    cumulativeWeights = cumulativeWeights/cumulativeWeights(end);

    q = zeros(1, numel(probs));
    for j = 1:numel(probs)
        probability = probs(j);
        if probability <= 0
            index = 1;
        elseif probability >= 1
            index = numel(sortedValues);
        else
            index = find(cumulativeWeights >= probability - 4*eps(probability), 1, 'first');
        end
        q(j) = sortedValues(index);
    end
end
