function qdfTestBootstrapInitial
% Run from this directory in MATLAB or in GNU Octave with pkg load statistics.
% C(t)=X0+10t is observed through increments. Only count one informs X0.
rng(1, 'twister');
if exist('OCTAVE_VERSION', 'builtin')
    randp('state', 1);
    randg('state', 1);
end
t = (0:11)';
y = [20; 9; 8; 12; 10; 12; 8; 13; 11; 8; 10; 11];
vars = struct('fit_index', 1, 'fit_diff', 1);
curve = @(x0) quantdiffObservationCurve(x0 + 10*t, vars);
fit = @(observed) fminbnd(@(x0) quantdiffObjectiveValue(curve(x0), observed, 1, 0, 0), ...
                           .001, sum(observed), optimset('TolX', 1e-8));
xhat = fit(y);
assert(abs(xhat - 20) < 1e-4);
B = 300;
params = struct('fixI0', 0);
first = qdfBootstrapFirstObservation(params, y(1));
assert(isempty(first));
boot = qdfObservationDraws(curve(xhat), B, 1, 1, 1, 1, first);
refits = zeros(1, B);
for j = 1:B, refits(j) = fit(boot(:,j)); end
assert(max(abs(refits - boot(1,:))) < 1e-4);
ci = quantile(refits, [.025 .975]);
assert(ci(1) < 17 && ci(2) > 23);

params.conditionBootstrapOnFirst = true;
first = qdfBootstrapFirstObservation(params, y(1));
assert(first == 20);
held = qdfObservationDraws(curve(xhat), B, 1, 1, 1, 1, first);
assert(all(held(1,:) == 20));
assert(abs(fit(held(:,1)) - 20) < 1e-4);
params.fixI0 = 1;
params.conditionBootstrapOnFirst = false;
assert(qdfBootstrapFirstObservation(params, 20) == 20);
fprintf('Poisson X0: estimate %.2f; %d numerical refits; percentile interval [%.2f, %.2f].\n', ...
        xhat, B, ci(1), ci(2));

% Check each supported distribution with two series in the runner's block order.
means = [12 35; 8 4; 5 9];
scales = [2 1 2 1 .2 .5 2];
for dist = 0:6
    a = qdfObservationDraws(means, 100, dist, scales(dist+1), 1.5, 2, []);
    b = qdfObservationDraws(means, 100, dist, scales(dist+1), 1.5, 2, [11 31]);
    assert(all(std(a([1 4],:),0,2) > 0));
    assert(all(b(1,:) == 11) && all(b(4,:) == 31));
    assert(all(std(b([2 3 5 6],:),0,2) > 0));
end
[~, infoFree] = quantdiffNegativeNoiseShare(means, 2, 0, 2, false);
[~, infoFixed] = quantdiffNegativeNoiseShare(means, 2, 0, 2, true);
assert(infoFree.nPoints == 6 && infoFixed.nPoints == 4);

% Repeated independent datasets. Here the exact bootstrap MLE is the first
% simulated count, so later increments and numerical optimization are redundant.
truth = 20; repetitions = 300;
counts = poissrnd(truth, repetitions, 1);
covered = 0;
for k = 1:repetitions
    xboot = qdfObservationDraws(counts(k), 300, 1, 1, 1, 1, []);
    interval = quantile(xboot, [.025 .975]);
    covered = covered + (interval(1) <= truth && truth <= interval(2));
end
assert(covered/repetitions > .85 && covered/repetitions < .995);
fprintf('Coverage at mean 20: %d/%d; conditional intervals: %d/%d.\n', ...
        covered, repetitions, sum(counts == truth), repetitions);
end
