function [ok, reason] = qdfFitStatus(P, fitcurve, forecastcurve, timevect2, fval, F1, F2, dg, data1, vars, horizon, DT)
%QDFFITSTATUS Validate the returned fit and the trajectories used downstream.
% A legitimate optimum on a bound is retained. Tolerance covers numerical
% roundoff on each side independently of the opposite bound's magnitude.
ok = false;
n = size(data1,1);
nSeries = numel(vars.fit_index);
nStates = numel(vars.initial);
if ~isstruct(dg) || ~isscalar(dg) || ~isfield(dg,'converged') || ~isequal(dg.converged,true)
    reason = 'not_converged';
elseif ~finiteReal(fval) || ~isscalar(fval) || ~isfield(dg,'finalObjective') || ...
        ~finiteReal(dg.finalObjective) || ~isscalar(dg.finalObjective)
    reason = 'invalid_objective';
elseif ~finiteReal(P) || ~isvector(P) || ~isfield(dg,'LB') || ~isfield(dg,'UB') || ...
        ~finiteReal(dg.LB) || ~isvector(dg.LB) || ~finiteReal(dg.UB) || ~isvector(dg.UB) || ...
        numel(P) ~= numel(dg.LB) || numel(P) ~= numel(dg.UB) || any(dg.LB(:) > dg.UB(:))
    reason = 'invalid_parameters_or_bounds';
elseif any(P(:) < dg.LB(:) - 1e-10*max(1,abs(dg.LB(:)))) || ...
        any(P(:) > dg.UB(:) + 1e-10*max(1,abs(dg.UB(:))))
    reason = 'outside_bounds';
elseif ~finiteReal(fitcurve) || ~isequal(size(fitcurve),[n*nSeries,1]) || ...
        ~finiteReal(F1) || ~isequal(size(F1),[n,nStates])
    reason = 'invalid_fit_trajectory';
elseif ~finiteReal(forecastcurve) || ~isequal(size(forecastcurve),[(n+horizon)*nSeries,1]) || ...
        ~finiteReal(F2) || ~isequal(size(F2),[n+horizon,nStates])
    reason = 'invalid_forecast_trajectory';
elseif ~finiteReal(timevect2) || ~isvector(timevect2) || numel(timevect2) ~= n+horizon || ...
        any(abs(timevect2(:)-[data1(:,1); data1(end,1)+(1:horizon)']*DT) > 1e-9)
    reason = 'invalid_time_grid';
else
    ok = true;
    reason = 'accepted';
end
end

function ok = finiteReal(x)
ok = isnumeric(x) && ~isempty(x) && isreal(x) && all(isfinite(x(:)));
end
