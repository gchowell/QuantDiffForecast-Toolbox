function [summary, byHorizon] = qdfComparisonMeans(AE, SE, C50, C95, WIS, WISL, WISB, OBS)
%QDFCOMPARISONMEANS Summarize absolute scores and paired baseline scores.
% Model inputs are windows x leads x models. WISB and OBS are windows x
% leads. A disabled or unavailable baseline has missing WISB entries.
% Column order follows quantdiffCompareForecasts, with the lead prepended
% to each byHorizon row. Model and lead order match the per-target table.
[~, nH, K] = size(WIS);
common = all(isfinite(WIS), 3);
summary = nan(K, 11);
byHorizon = nan(K * nH, 12);
for k = 1:K
    for h = 1:nH
        byHorizon((k-1)*nH+h, :) = [h, localMeans(AE(:,h,k), SE(:,h,k), ...
            C50(:,h,k), C95(:,h,k), WIS(:,h,k), WISL(:,h,k), WISB(:,h), common(:,h))];
    end
    summary(k,:) = localMeans(AE(:,:,k), SE(:,:,k), C50(:,:,k), C95(:,:,k), ...
        WIS(:,:,k), WISL(:,:,k), WISB, common);
end
% Full-horizon coverage requires all observations. Lead scores remain available.
if any(~isfinite(OBS(:)))
    summary(:,3:4) = NaN;
end
end

function v = localMeans(ae, se, c50, c95, wis, wisl, wisb, use)
% [MAE RMSE coverage50 coverage95 WIS WIS_log WIS_baseline relWIS n WIS_paired nBaseline]
paired = use & isfinite(wisb);
v = nan(1, 11);
v(9) = nnz(use);
v(11) = nnz(paired);
if v(9) > 0
    v(1:6) = [mean(ae(use)), sqrt(mean(se(use))), 100 * mean(c50(use)), ...
        100 * mean(c95(use)), mean(wis(use)), mean(wisl(use))];
end
if v(11) > 0
    v(7) = mean(wisb(paired));
    v(10) = mean(wis(paired));
    if v(7) > 0, v(8) = v(10) / v(7); end
end
end
