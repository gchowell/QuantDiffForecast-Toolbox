function med = qdfPooledModelMedian(members,weights,nRows)
% Inverse-CDF median of noise-free trajectories. Each member retains its mass.
active = find(weights>0);
med = NaN(nRows,1);
if any(cellfun(@(s) ~isfield(s,'forecast1') || isempty(s.forecast1),members(active)))
    return  % Older saved runs may contain only predictive draws.
end
curves = cellfun(@(s) s.forecast1,members(active),'UniformOutput',false);
curveWeights = cell(size(curves));
for k=1:numel(curves)
    n = size(curves{k},2);
    curveWeights{k} = repmat(weights(active(k))/n,1,n);
end
draws = [curves{:}];
mass = [curveWeights{:}];
for t=1:nRows
    med(t) = qdfWeightedEmpiricalQuantiles(draws(t,:),mass,0.5);
end
end
