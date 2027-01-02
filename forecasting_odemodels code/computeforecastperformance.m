function [RMSECS, MSECS, MAECS, PICS, MISCS, RMSEFS, MSEFS, MAEFS, PIFS, MISFS] = computeforecastperformance(data1,datalatest,curvesforecasts1,curvesforecasts2,forecastingperiod)
% Score the issued median and 95% interval. The first input of draws may
% also be a column containing the already issued point forecast.
n = size(data1,1);
rows = 1:n+forecastingperiod;
point = qdfPredictiveQuantiles(curvesforecasts1(rows,:),0.5);
limits = qdfPredictiveQuantiles(curvesforecasts2(rows,:),[0.025 0.975]);
lower = limits(:,1);
upper = limits(:,2);

truth = [datalatest(1:n,2); qdfForecastTruth(datalatest,n,forecastingperiod)];
err = truth - point;
hits = qdfIntervalHits(truth,lower,upper);
intervalScore = (upper-lower) + (2/0.05)*((lower-truth).*(truth<lower) + (truth-upper).*(truth>upper));

c = 1:n;
MSECS = mean(err(c).^2);
RMSECS = sqrt(MSECS);
MAECS = mean(abs(err(c)));
PICS = 100*mean(hits(c));
MISCS = mean(intervalScore(c));

RMSEFS = []; MSEFS = []; MAEFS = []; PIFS = []; MISFS = [];
if forecastingperiod > 0
    % A missing target invalidates its own and every later running mean.
    lead = (1:forecastingperiod)';
    f = n+lead;
    MSEFS = [lead, cumsum(err(f).^2)./lead];
    RMSEFS = [lead, sqrt(MSEFS(:,2))];
    MAEFS = [lead, cumsum(abs(err(f)))./lead];
    PIFS = [lead, 100*cumsum(hits(f))./lead];
    MISFS = [lead, cumsum(intervalScore(f))./lead];
end
end
