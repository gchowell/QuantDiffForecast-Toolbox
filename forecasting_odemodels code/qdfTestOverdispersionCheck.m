function qdfTestOverdispersionCheck()
% Checks of the over-dispersion warning of Poisson fits and of the default
% fitting method. Run from the MATLAB code directory. In Octave, run
% pkg load statistics first. No table and no toolbox optimizer are needed:
% the one fit below uses ode45 and fminsearch.

warnId = 'QuantDiffForecast:overdispersion';
warnState = warning('on', warnId);
restoreWarn = onCleanup(@() warning(warnState));

% --- Threshold: chi2inv(level, dof)/dof without a toolbox --------------------
% Reference quantiles of the chi-square distribution: 34.8053 (0.99, 18 df),
% 76.1539 (0.99, 50 df), 28.8693 (0.95, 18 df).
mu = 10 * exp(0.2 * (0:19)');
[~, ~, info] = quantdiffCheckOverdispersion(mu, mu, 1, 1, 1);
assert(info.dof == 18 && info.nUsed == 19 && info.excludedFixed == 1);
assert(abs(info.threshold - 34.8053/18) < 1e-4, 'Threshold for 18 df is %g.', info.threshold);
t50 = 10 * exp(0.05 * (0:51)');
[~, ~, info50] = quantdiffCheckOverdispersion(t50, t50, 1, 1, 1);
assert(info50.dof == 50 && abs(info50.threshold - 76.1539/50) < 1e-4);
[~, ~, info95] = quantdiffCheckOverdispersion(mu, mu, 1, 1, 1, 1, 0.95);
assert(abs(info95.threshold - 28.8693/18) < 1e-4 && info95.level == 0.95);

% --- Known dispersion ---------------------------------------------------------
% Residuals s*sqrt(mu)*(-1)^i give sum((y-mu).^2./mu) = s^2*nUsed exactly, so
% phi = s^2*nUsed/dof. The first point is fixed (fixI0 = 1) and not counted.
signs = (-1) .^ (1:20)';
for target = [1 6]
    s = sqrt(target * 18 / 19);
    y = mu + s * sqrt(mu) .* signs;
    y(1) = mu(1);
    lastwarn('', '');
    [flagged, phi, info] = quantdiffCheckOverdispersion(y, mu, 1, 1, 1, 3);
    [~, id] = lastwarn;
    assert(abs(phi - target) < 1e-10, 'Pearson dispersion %g, expected %g.', phi, target);
    assert(abs(info.widthFactor - sqrt(target)) < 1e-10);
    if target == 1
        assert(~flagged && isempty(id), 'Poisson-like data must not be flagged.');
    else
        assert(flagged && strcmp(id, warnId), 'Over-dispersed data must be flagged with %s.', warnId);
    end
end

% Just below and just above the threshold.
thr = 34.8053 / 18;
for step = [-0.01 0.01]
    s = sqrt((thr + step) * 18 / 19);
    y = mu + s * sqrt(mu) .* signs;
    y(1) = mu(1);
    lastwarn('', '');
    flagged = quantdiffCheckOverdispersion(y, mu, 1, 1, 1);
    assert(flagged == (step > 0));
end

% Two stacked series: the fixed first point of each one is excluded.
y2 = [mu; 3*mu] + sqrt(6*36/38) * sqrt([mu; 3*mu]) .* [signs; signs];
y2([1 21]) = [mu(1); 3*mu(1)];
lastwarn('', '');
[flagged, phi, info] = quantdiffCheckOverdispersion(y2, [mu; 3*mu], 2, 2, 1);
assert(flagged && info.excludedFixed == 2 && info.nUsed == 38 && info.dof == 36);
assert(abs(phi - 6) < 1e-10);

% Too few points: no estimate, no warning, no error.
lastwarn('', '');
[flagged, phi, info] = quantdiffCheckOverdispersion([4; 9; 12], [4; 8; 13], 2, 1, 1);
[~, id] = lastwarn;
assert(~flagged && isnan(phi) && isnan(info.threshold) && isempty(id));

% An invalid level is an input error.
failed = false;
try
    quantdiffCheckOverdispersion(mu, mu, 1, 1, 1, 1, 1.5);
catch err
    failed = strcmp(err.identifier, 'QuantDiffForecast:overdispersionLevel');
end
assert(failed, 'A level outside (0,1) must be rejected.');

% --- Simulated counts: false alarms and detection ----------------------------
% 300 datasets of 30 daily counts around the same mean. Poisson data should be
% flagged in about 1% of the datasets, negative binomial data with
% VAR = 6*mean (the alpha = 5 of the recovery study) in nearly all of them.
% The residuals are taken around the true means, so no curve quantity is
% estimated (numCurveParams = 0) and the dispersion has expectation 6: its
% standard deviation is about 2 per dataset, 0.11 for the mean of 300.
state = rng;
restoreRng = onCleanup(@() rng(state));
rng(7, 'twister');
if exist('OCTAVE_VERSION', 'builtin')
    randp('state', 7);
    randg('state', 7);
end
means = 5 * exp(0.18 * (0:29)');
nSim = 300;
pois = qdfObservationDraws(means, nSim, 1, 1, 1, 1, means(1));
negb = qdfObservationDraws(means, nSim, 3, 5, 1, 1, means(1));
hitsPois = 0; hitsNegb = 0; phiNegb = zeros(nSim, 1);
quiet = warning('off', warnId);
for j = 1:nSim
    hitsPois = hitsPois + quantdiffCheckOverdispersion(pois(:,j), means, 0, 1, 1);
    [f, phiNegb(j)] = quantdiffCheckOverdispersion(negb(:,j), means, 0, 1, 1);
    hitsNegb = hitsNegb + f;
end
warning(quiet);
assert(hitsPois / nSim < 0.05, 'Poisson data were flagged in %.1f%% of the datasets.', 100*hitsPois/nSim);
assert(hitsNegb / nSim > 0.95, 'Over-dispersed data were flagged in only %.1f%% of the datasets.', 100*hitsNegb/nSim);
assert(abs(mean(phiNegb) - 6) < 0.6, 'Mean dispersion %g, expected about 6.', mean(phiNegb));
fprintf('Simulated counts: Poisson flagged in %.1f%%, VAR = 6*mean flagged in %.1f%% (mean dispersion %.2f).\n', ...
    100*hitsPois/nSim, 100*hitsNegb/nSim, mean(phiNegb));

% --- Default fitting method ---------------------------------------------------
global method1 %#ok<GVMIS>
methodBefore = method1;
restoreMethod = onCleanup(@() localSetMethod(methodBefore));
[file, ~, ~, dist1, ~, ~, model, params, vars] = options_fit;
assert(method1 == 3 && dist1 == 3, 'options_fit must default to the negative binomial likelihood (method 3).');

% --- 1918 influenza: Poisson fit of the first 17 observations ----------------
% beta is fitted by Poisson likelihood (toolbox objective and observation
% mapping; ode45 and fminsearch in place of ode15s and fmincon). The data are
% more variable than the Poisson model allows, so the check must warn.
src = fileparts(mfilename('fullpath'));
flu = load(fullfile(src, 'input', file));
train = flu(1:17, :);
obj = @(v) localPoissonScore(exp(v), train, model, params, vars);
[v, fval, flag] = fminsearch(obj, log(params.initial(1)), optimset('TolX', 1e-8, 'TolFun', 1e-10));
assert(flag > 0 && isfinite(fval));
betaHat = exp(v);
fitcurve = localCurve(train(:,1), betaHat, train(1,2), model, params, vars);
lastwarn('', '');
[flagged, phi, info] = quantdiffCheckOverdispersion(train(:,2), fitcurve, 1, 1, params.fixI0, 1);
[~, id] = lastwarn;
fprintf('1918 influenza, Poisson fit of 17 observations: beta = %.4f, Pearson dispersion %.2f (threshold %.2f, %d points).\n', ...
    betaHat, phi, info.threshold, info.nUsed);
% Reference values from the Python package (run_fit with method1 = 1).
assert(abs(betaHat - 0.7718) < 2e-3, 'beta = %g.', betaHat);
assert(abs(phi - 6.01) < 0.15, 'Pearson dispersion %g.', phi);
assert(flagged && strcmp(id, warnId));

disp('qdfTestOverdispersionCheck: all checks passed.');
end


function localSetMethod(value)
global method1 %#ok<GVMIS>
method1 = value;
end

function s = localPoissonScore(beta, data, model, params, vars)
s = Inf;
if ~isfinite(beta) || beta < params.LB(1) || beta > params.UB(1)
    return
end
mu = localCurve(data(:,1), beta, data(1,2), model, params, vars);
s = quantdiffObjectiveValue(mu, data(:,2), 1, 1, 1, 1, params.fixI0);
end

function mu = localCurve(t, beta, firstObs, model, params, vars)
p = params.initial;
p(1) = beta;
ic = quantdiffInitialConditions([p firstObs 1 1], params, vars);
[~, F] = ode45(@(time, state) model.fc(time, state, p, params.extra0), t, ic(:), ...
    odeset('RelTol', 1e-9, 'AbsTol', 1e-10));
mu = quantdiffObservationCurve(F, vars);
end
