function qdfTestNoiseAndLikelihood()
% Checks of the v2.2.0 changes to the observation noise and to the method 5
% likelihood. Run from the MATLAB code directory. In Octave, run
% pkg load statistics first. No table and no optimizer are needed.

% --- Method 5 likelihood against a reference without large differences --------
% For integer counts, gammaln(y+m) - gammaln(m) - y*log(m) = sum_{j<y} log1p(j/m),
% so the objective can be summed without subtracting large numbers:
%   -sum( sum_{j<y} log1p(j/m) + y*log(mu) - y*log1p(v) - mu*log1p(v)/v ),
% with odds v = alpha*mu^(d-1) and size m = mu/v.
mu = [0.4; 3.7; 21; 160; 2300; 41000];
y  = [1;   2;   30; 141; 2500; 39000];
worst = 0;
for alpha = [1e-12 1e-10 1e-8 1e-6 1e-4 0.01 1 50]
    for d = [0.6 1 1.5 2 3 5]
        ref = localReference(mu, y, alpha, d);
        val = quantdiffObjectiveValue(mu, y, 5, alpha, d);
        worst = max(worst, abs(val-ref));
    end
end
% The former form was off by 1 at alpha = 1e-8 and by 1e-2 at alpha = 1e-6 here.
% The reference is a plain sum of up to 39000 terms, good to about 1e-8 itself.
assert(worst < 1e-6, 'Method 5 likelihood differs from the reference by %g.', worst);

% Poisson limit: without over-dispersion the objective is the Poisson one.
pois = quantdiffObjectiveValue(mu, y, 1, 1, 1);
for alpha = [1e-10 1e-12 1e-14]
    assert(abs(quantdiffObjectiveValue(mu, y, 5, alpha, 1.5)-pois) < 1e-5);
end
% d = 1 is the method 3 model and d = 2 the method 4 model.
assert(abs(quantdiffObjectiveValue(mu, y, 5, 0.7, 1)-quantdiffObjectiveValue(mu, y, 3, 0.7, 1)) < 1e-8);
assert(abs(quantdiffObjectiveValue(mu, y, 5, 0.05, 2)-quantdiffObjectiveValue(mu, y, 4, 0.05, 1)) < 1e-8);
% A zero count and a fixed first observation are handled as in the other methods.
z = quantdiffObjectiveValue([5; 8; 12], [5; 0; 14], 5, 0.3, 1.4, 1, true);
assert(abs(z-localReference([8; 12], [0; 14], 0.3, 1.4)) < 1e-10);

% --- Observation noise -----------------------------------------------------------
state = rng;
restore = onCleanup(@() rng(state));
rng(3);
yi = cumsum([4 9 0 25 60 140 0.0004 300]');
M = 400;
% VAR = factor1*mean with factor1 <= 1 has no negative binomial: Poisson draws.
for factor1 = [1 0.7]
    draws = AddErrorStructure(yi, M, 2, factor1, 1);
    assert(isequal(size(draws), [8 M]) && all(isfinite(draws(:))) && all(draws(1,:) == yi(1)));
    assert(all(all(draws(2:end,:) == round(draws(2:end,:)))) && all(draws(:) >= 0));
    assert(abs(mean(draws(6,:))-140) < 4*sqrt(140/M));       % Poisson: variance = mean
    assert(abs(var(draws(6,:))/140-1) < 0.3);
end
% Over-dispersed draws keep their variance: VAR = 3*mean.
draws = AddErrorStructure(yi, M, 2, 3, 1);
assert(abs(var(draws(6,:))/(3*140)-1) < 0.3 && all(isfinite(draws(:))));
% alpha*mean^(d-1) below rounding error: the Poisson limit instead of NaN.
draws = AddErrorStructure(cumsum([2 0.001 0.002 5]'), M, 5, 1e-8, 5);
assert(all(isfinite(draws(:))));
% Every supported code gives finite draws of the right size.
specs = [0 5 1; 1 1 1; 2 3 1; 3 0.8 1; 4 0.05 1; 5 0.02 1.8; 6 7 1];
for s = 1:size(specs,1)
    draws = AddErrorStructure(yi, 5, specs(s,1), specs(s,2), specs(s,3));
    assert(isequal(size(draws), [8 5]) && all(isfinite(draws(:))));
end
% An unsupported code and a non-finite scale are errors.
assert(strcmp(localErrorId(@() AddErrorStructure(yi, 2, 9, 1, 1)), 'QuantDiffForecast:AddErrorStructure:UnsupportedDist'));
assert(strcmp(localErrorId(@() AddErrorStructure(yi, 2, 0, NaN, 1)), 'QuantDiffForecast:AddErrorStructure:InvalidDraws'));

fprintf('Noise and method 5 likelihood checks passed (largest likelihood error %.1e).\n', worst);
end


function value = localReference(mu, y, alpha, d)
total = 0;
for i = 1:numel(mu)
    v = alpha*mu(i)^(d-1);
    m = mu(i)/v;
    rising = sum(log1p((0:y(i)-1)/m));
    total = total + rising + y(i)*log(mu(i)) - y(i)*log1p(v) - mu(i)*log1p(v)/v;
end
value = -total;
end


function id = localErrorId(fh)
id = '';
try
    fh();
catch err
    id = err.identifier;
end
end
