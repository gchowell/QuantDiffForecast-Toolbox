function firstObserved = qdfBootstrapFirstObservation(params, observed)
% Empty selects a new draw from each fitted first mean.
conditionFirst = params.fixI0 || (isfield(params, 'conditionBootstrapOnFirst') && ...
    ~isempty(params.conditionBootstrapOnFirst) && params.conditionBootstrapOnFirst);
if conditionFirst
    firstObserved = observed;
else
    firstObserved = [];
end
end
