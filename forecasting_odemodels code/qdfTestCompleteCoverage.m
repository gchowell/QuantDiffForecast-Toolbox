function qdfTestCompleteCoverage()
%QDFTESTCOMPLETECOVERAGE  Every outcome through h is required for coverage.
% Run in the toolbox code folder. In Octave load statistics and a table package.
data = [(0:5)' [2;3;4;0;6;9]];
bounds = [2 2;3 3;4 4;0 2;3 5;7 9];
draws = repelem(bounds,1,50);
hits = [1;0;1];   % Both endpoints count. A zero can be observed.
for mask = 0:7
    missing = logical(bitget(mask,1:3));
    obs = data;
    expected = hits;
    obs(3+find(missing),2) = NaN;
    expected(missing) = NaN;
    checkScores(obs,draws,expected);
end
for available = 0:2
    expected = hits;
    expected(available+1:end) = NaN;
    checkScores(data(1:3+available,:),draws,expected);
end
for invalid = [-Inf Inf]
    obs = data;
    obs(5,2) = invalid;
    checkScores(obs,draws,[1;NaN;1]);
end

% Exact quantiles of an ensemble with unequal numbers of draws.
obs = data;
obs(5,2) = NaN;
[qc,qf,levels] = computeQuantiles(data(1:3,:),draws,3);
pool = getensemble_linearpool_from_curves([.25 .75],draws,draws(:,1:2:end), ...
    'ProbsOut',levels,'Nens',0);
[~,f] = computeScoresFromQuantiles(pool,levels,obs,3,3);
assert(isequaln(f(:,4),[100;NaN;NaN]));
qbad = qf;
qbad(2,2) = NaN;
[~,f] = computeScoresFromQuantiles([qc;qbad],levels,data,3,3);
assert(isequaln(f(:,4),[100;NaN;NaN]));

% For totals a missing observation makes that block unavailable.
s = quantdiffForecastScores([draws;4*ones(1,100)],[obs;6 4],3,4,'Aggregate',2);
assert(isequaln(s.perHorizon.cover95,[NaN;1]));
assert(all(isnan(s.cumulative.coverage95)) && isnan(s.summary.coverage50));

% A deleted timestamp must never silently shift later observations.
gap = data;
gap(5:6,1) = gap(5:6,1)+1;
rejectGap(@() computeforecastperformance(data(1:3,:),gap,draws,draws,3));
rejectGap(@() quantdiffForecastScores(draws,gap,3,3));
rejectGap(@() computeScoresFromQuantiles([qc;qf],levels,gap,3,3));
fprintf('Complete-horizon coverage checks passed.\n');
end

function checkScores(obs,draws,hits)
cal = obs(1:3,:);
[~,~,~,pc,~,~,mse,mae,pif,~] = computeforecastperformance(cal,obs,draws,draws,3);
[~,wis,qc,qf] = computeWIS(cal,obs,draws,3);
[~,~,levels] = computeQuantiles(cal,draws,3);
[~,f] = computeScoresFromQuantiles([qc;qf],levels,obs,3,3);
s = quantdiffForecastScores(draws,obs,3,3);
expected = 100*[hits(1);mean(hits(1:2));mean(hits)];
assert(pc == 100);
checkEqual(pif(:,2),expected);
checkEqual(f(:,4),expected);
checkEqual(s.perHorizon.coverage95_pct_at_lead,100*hits);
checkEqual(s.perHorizon.coverage95_pct_through_lead,expected);
checkEqual(s.cumulative.coverage95,expected);
checkEqual(s.summary.coverage95,expected(end));
assert(s.summary.nScored == nnz(isfinite(hits)));
losses = [mae(:,2),mse(:,2),wis(:,2)];
assert(isequal(isnan(losses),repmat(isnan(expected),1,3)));
checkEqual(losses,f(:,[2 3 5]));
checkEqual(losses,[s.cumulative.MAE,s.cumulative.MSE,s.cumulative.WIS]);
end

function checkEqual(actual,expected)
assert(isequal(size(actual),size(expected)));
assert(all((isnan(actual(:)) & isnan(expected(:))) | abs(actual(:)-expected(:)) < 1e-10));
end

function rejectGap(fn)
try
    fn();
catch err
    assert(strcmp(err.identifier,'QuantDiffForecast:ForecastTimes'));
    return
end
error('Expected a missing forecast time to raise an error.');
end
