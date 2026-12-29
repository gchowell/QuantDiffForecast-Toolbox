function [P, residual, fitcurve, forecastcurve, timevect2, initialguess, fval, F1, F2, dg, attempts] = ...
        qdfValidatedFit(data1, params0, numstartpoints, DT, model, params, vars, horizon, isBootstrap, fitFunction)
%QDFVALIDATEDFIT Retry the same data with more starts, never a replacement dataset.
% The ordinary first call uses the caller's RNG exactly as before. Additional
% starts use a private, reproducible sequence and leave the caller's RNG intact.
% The optional function handle allows deterministic tests without an optimizer.
if nargin < 10, fitFunction = @fit_model; end
if isBootstrap
    starts = [1,5,10];
else
    starts = [numstartpoints, max(5,2*numstartpoints), max(10,4*numstartpoints)];
end
attempts = struct('numstartpoints',{},'expandedBudget',{},'accepted',{}, ...
    'reason',{},'objective',{},'optimizerExitflag',{},'converged',{},'message',{});
for k = 1:numel(starts)
    if k == 2
        prior = rng;
        restore = onCleanup(@() rng(prior)); %#ok<NASGU>
        rng(randi(2^31-1),'twister');
    end
    if k == 3, params = expandBudget(params); end
    P=[]; residual=[]; fitcurve=[]; forecastcurve=[]; timevect2=[]; initialguess=[];
    fval=NaN; F1=[]; F2=[]; message='';
    try
        [P,residual,fitcurve,forecastcurve,timevect2,initialguess,fval,F1,F2,dg] = ...
            fitFunction(data1,params0,starts(k),DT,model,params,vars,horizon);
        [ok,reason] = qdfFitStatus(P,fitcurve,forecastcurve,timevect2,fval,F1,F2,dg,data1,vars,horizon,DT);
        if numel(P) ~= numel(params0)
            ok = false; reason = 'parameter_count';
        end
    catch ME
        ok = false;
        reason = 'fit_exception';
        message = sprintf('%s %s', ME.identifier, ME.message);
        dg = struct('optimizerExitflag',NaN,'converged',false,'finalObjective',NaN);
    end
    if ~isfield(dg,'optimizerExitflag'), dg.optimizerExitflag = NaN; end
    if ~isfield(dg,'converged'), dg.converged = false; end
    dg.accepted = ok;
    dg.reason = reason;
    dg.attemptCount = k;
    attempts(k) = struct('numstartpoints',starts(k),'expandedBudget',k==3, ...
        'accepted',ok,'reason',reason,'objective',fval,'optimizerExitflag',dg.optimizerExitflag, ...
        'converged',dg.converged,'message',message);
    if ok, return, end
end
end

function p = expandBudget(p)
% Match fit_model's defaults when no overrides are supplied.
if ~isfield(p,'optimOptions') || isempty(p.optimOptions), p.optimOptions = struct(); end
for name = {'MaxFunctionEvaluations','MaxIterations'}
    key = name{1};
    if ~isfield(p.optimOptions,key) || isempty(p.optimOptions.(key))
        p.optimOptions.(key) = 20000;
    end
    p.optimOptions.(key) = 2*p.optimOptions.(key);
end
if ~isfield(p,'polish_budget') || isempty(p.polish_budget), p.polish_budget = 100; end
p.polish_budget = 2*p.polish_budget;
end
