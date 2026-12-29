function [b, numericalAudit] = qdfBootstrapWindow(data1, P0, curve, DT, model, params, vars, ...
        horizon, method, dist, factor, power, firstObserved, requested, numericalAudit, cc, fitFunction)
%QDFBOOTSTRAPWINDOW Draw once per dataset and retain only validated refits.
% Audit rows use the original dataset indices. All numerical results use the
% same compact ordering, find(numericalAudit.bootstrapAccepted(cc,:)).
if nargin < 17, fitFunction = @fit_model; end
nSeries = numel(vars.fit_index);
nStates = numel(vars.initial);
nCalib = size(data1,1);
nForecast = (nCalib+horizon)*nSeries;
nParameters = numel(P0);
accepted = false(1,requested);
retried = false(1,requested);
b.parameters = nan(requested,nParameters);
b.objectives = nan(requested,1);
b.LB = nan(requested,nParameters);
b.UB = nan(requested,nParameters);
b.fitted = nan(nCalib*nSeries,requested);
b.simulated = nan(nCalib*nSeries,requested);
b.forecast = nan(nForecast,requested);
b.draws = nan(nForecast,20*requested);
b.states = cell(nStates,requested);
b.times = [];
count = 0;
for j=1:requested
    % Generate the dataset once, outside the retry loop. In particular, X0
    % and its data-dependent box are identical across all attempts.
    try
        sim = qdfObservationDraws(curve,1,dist,factor,power,nSeries,firstObserved);
        if ~isequal(size(sim),[nCalib*nSeries,1]) || ~isreal(sim) || any(~isfinite(sim(:)))
            error('QuantDiffForecast:InvalidDraws','Invalid simulated observations.');
        end
    catch ME
        dg = struct('accepted',false,'attemptCount',0,'reason','simulation_exception', ...
            'converged',false,'optimizerExitflag',NaN,'finalObjective',NaN, ...
            'message',sprintf('%s %s',ME.identifier,ME.message));
        numericalAudit.bootstrapFits{cc,j} = dg;
        numericalAudit.bootstrapAttempts{cc,j} = [];
        continue
    end
    dataset = [data1(:,1),reshape(sim,nCalib,nSeries)];
    varsBoot = vars;
    varsBoot.window.firstObs = dataset(1,2:end);
    [P,~,fitted,forecast,times,~,objective,~,states,dg,attempts] = ...
        qdfValidatedFit(dataset,P0,1,DT,model,params,varsBoot,horizon,true,fitFunction);
    retried(j) = numel(attempts) > 1;
    numericalAudit.bootstrapAttempts{cc,j} = attempts;
    if dg.accepted
        if (method == 0 && any(dist == [0 2])) || (method == 6 && dist == 6)
            scale = factor;
            exponent = 0;
        else
            scale = P(end-1);
            exponent = P(end);
        end
        try
            draws = qdfObservationDraws(forecast,20,dist,scale,exponent,nSeries,firstObserved);
            if ~isequal(size(draws),[nForecast,20]) || ~isreal(draws) || any(~isfinite(draws(:)))
                error('QuantDiffForecast:InvalidDraws','Invalid predictive draws.');
            end
        catch ME
            dg.accepted = false;
            dg.reason = 'prediction_exception';
            dg.message = sprintf('%s %s',ME.identifier,ME.message);
        end
    end
    numericalAudit.bootstrapFits{cc,j} = dg;
    if ~dg.accepted
        numericalAudit.unresolvedData{cc,j} = dataset;
        continue
    end
    accepted(j) = true;
    count = count + 1;
    b.parameters(count,:) = P(:)';
    b.objectives(count) = objective;
    b.LB(count,:) = dg.LB(:)';
    b.UB(count,:) = dg.UB(:)';
    b.fitted(:,count) = fitted;
    b.simulated(:,count) = sim;
    b.forecast(:,count) = forecast;
    b.draws(:,(count-1)*20+(1:20)) = draws;
    for s=1:nStates
        b.states{s,count} = states(:,s);
    end
    b.times = times;
end
if count < requested
    b.parameters = b.parameters(1:count,:);
    b.objectives = b.objectives(1:count,:);
    b.LB = b.LB(1:count,:);
    b.UB = b.UB(1:count,:);
    b.fitted = b.fitted(:,1:count);
    b.simulated = b.simulated(:,1:count);
    b.forecast = b.forecast(:,1:count);
    b.draws = b.draws(:,1:20*count);
    b.states = b.states(:,1:count);
end
numericalAudit.bootstrapAccepted(cc,:) = accepted;
numericalAudit.bootstrapStatus(cc) = qdfBootstrapStatus(vars.window.tstart,requested,count, ...
    nnz(retried),nnz(retried & accepted),true,params);
end
