function qdfTestComparisonMasks
%QDFTESTCOMPARISONMASKS Absolute scores and paired baseline comparisons.
% Uses the same numeric summaries as quantdiffCompareForecasts, without tables.
[~, short] = qdfEmpiricalTargets((1:10)', 2, 7, 1, 200);
[~, longer] = qdfEmpiricalTargets((1:12)', 2, 7, 1, 200);
assert(all(isnan(short(:))) && all(isfinite(longer(:))));

% Two origins, two leads, two models. Only the second origin has a baseline.
wis = cat(3, [10 8; 2 4], [2 10; 1 3]);
hits = cat(3, [1 1; 0 1], [1 0; 1 0]);
obs = [1 2; 3 4];
base = [NaN NaN; 1 3];
[sm, by] = qdfComparisonMeans(wis, wis.^2, hits, hits, wis, wis, base, obs);
[off, offBy] = qdfComparisonMeans(wis, wis.^2, hits, hits, wis, wis, nan(2), obs);
% The first six scores and the model count are invariant to baseline availability.
assert(isequal(sm(:,[1:6 9]), off(:,[1:6 9])));
assert(isequal(by(:,[1:7 10]), offBy(:,[1:7 10])));
assert(all(all(isnan(off(:,[7 8 10])))) && all(off(:,11)==0));
assert(all(all(isnan(offBy(:,[8 9 11])))) && all(offBy(:,12)==0));
assert(isequal(sm(:,1), [6;4]) && isequal(sm(:,4), [75;50]));
assert(abs(sm(1,2) - sqrt(46)) < 1e-12);
% [WIS WIS_baseline relWIS nTargets WIS_paired nTargetsBaseline].
assert(isequal(sm(:,[5 7:11]), [6 2 1.5 4 3 2; 4 2 1 4 2 2]));
assert(isequal(by(:,[1 6 8 10:12]), ...
    [1 6 1 2 2 1; 2 6 3 2 4 1; 1 1.5 1 2 1 1; 2 6.5 3 2 3 1]));
assert(max(abs(by(:,9)-[2;4/3;1;1])) < 1e-12);

% A missing model score removes a target for every model. A perfect
% baseline still counts as paired, but its relative score is undefined.
wis(1,2,2) = NaN;
wis(2,2,:) = NaN;
obs(2,2) = NaN;
base(2,1) = 0;
[sm, by] = qdfComparisonMeans(wis, wis.^2, hits, hits, wis, wis, base, obs);
assert(all(sm(:,9)==2) && all(sm(:,11)==1));
assert(all(sm(:,7)==0) && all(isnan(sm(:,8))));
assert(all(all(isnan(sm(:,3:4)))) && all(isfinite(by([1 3],5))));
assert(all(all(by([2 4],[10 12])==0)) && all(isnan(by([2 4],6))));
disp('Passed comparison checks for short histories, paired WIS, zero denominators and missing targets.');
end
