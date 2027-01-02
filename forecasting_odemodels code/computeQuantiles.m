function [quantilesc1,quantilesf1, alphaquantiles]=computeQuantiles(data1,curvesforecasts2,forecastingperiod)
% The issued quantiles use the same inverse empirical CDF as the linear pool.
alphaquantiles=[0.010, 0.025, 0.050, 0.100, 0.150, 0.200, 0.250, 0.300, 0.350, 0.400, 0.450, 0.500, 0.550, 0.600, 0.650, 0.700, 0.750, 0.800, 0.850, 0.900, 0.950, 0.975, 0.990];

n = size(data1,1);
issued = qdfPredictiveQuantiles(curvesforecasts2(1:n+forecastingperiod,:),alphaquantiles);
quantilesc1 = issued(1:n,:);
quantilesf1 = issued(n+1:end,:);
end
