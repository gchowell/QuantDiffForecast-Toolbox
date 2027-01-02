function qdfTestInfluenzaForecastOctave
% GNU Octave regression for first-observation sampling and prospective dates.
% Run "pkg load statistics" first. Use Octave's lsode/fminsearch to fit the
% example; the observation mapping, likelihood, sampler and export grid are
% the toolbox functions. The MATLAB runner uses ode15s/fmincon/MultiStart.
src = fileparts(mfilename('fullpath'));
[file,~,~,dist,~,~,model,params,vars] = options_forecast_SEIR_flu1918_dist1_3;
flu = load(fullfile(src, 'input', [file '.txt']));
train = flu(1:17,:);
target = (train(1,1):train(end,1)+10)';
rng(11, 'twister');
randg('state', 11);
randp('state', 11);
B = 16;
for fixed = [1 0]
    params.fixI0 = fixed;
    first = qdfBootstrapFirstObservation(params, train(1,2));
    start = [params.initial(1), 1];
    if ~fixed, start(3) = train(1,2); end
    fitted = refit(train, start, model, params, vars);
    mu = trajectory(train(:,1), fitted, train(1,2), model, params, vars);
    ystar = qdfObservationDraws(mu, B, dist, fitted(2), 1, 1, first);
    if fixed
        assert(all(ystar(1,:) == train(1,2)));
    else
        assert(std(ystar(1,:)) > 0);
    end
    predictive = zeros(numel(target), 20*B);
    for j = 1:B
        bfit = refit([train(:,1), ystar(:,j)], fitted, model, params, vars);
        forecast = trajectory(target, bfit, ystar(1,j), model, params, vars);
        predictive(:, (j-1)*20+(1:20)) = qdfObservationDraws(forecast, 20, dist, bfit(2), 1, 1, first);
    end
    issued = qdfForecastData(target, train(:,2), qdfPredictiveQuantiles(predictive,0.5));
    assert(isequal(issued(1:17,2), train(:,2)));
    assert(all(isnan(issued(18:end,2))) && all(isfinite(issued(:,3))));
    [matched, rows] = ismember(flu(18:27,1), issued(:,1));
    assert(all(matched) && isequal(rows, (18:27)'));
    fprintf('1918 influenza, fixI0=%d: %d refits, 10/10 dates matched; first forecast median %.1f.\n', ...
            fixed, B, issued(18,3));
end
end

function fitted = refit(data, start, model, params, vars)
options = optimset('TolX', 2e-5, 'TolFun', 1e-5, 'MaxIter', 600, 'MaxFunEvals', 1500);
[v, obj, flag] = fminsearch(@(v) score(exp(v), data, model, params, vars), log(start), options);
assert(flag > 0 && isfinite(obj));
fitted = exp(v);
end

function s = score(x, data, model, params, vars)
% Bounds are those of the shipped options and fit_model's NB1/X0 slots.
s = Inf;
if any(~isfinite(x)) || x(1)<params.LB(1) || x(1)>params.UB(1) || x(2)<1e-8 || x(2)>1e4
    return
end
if ~params.fixI0 && (x(3)<.001 || x(3)>sum(abs(data(:,2))))
    return
end
mu = trajectory(data(:,1), x, data(1,2), model, params, vars);
s = quantdiffObjectiveValue(mu, data(:,2), 3, x(2), 1, 1, params.fixI0);
end

function mu = trajectory(t, x, observedFirst, model, params, vars)
p = params.initial;
p(1) = x(1);
x0 = observedFirst;
if ~params.fixI0, x0 = x(3); end
ic = quantdiffInitialConditions([p x0 x(2) 1], params, vars);
[F, status] = lsode(@(state,time) model.fc(time, state, p, params.extra0), ic(:), t);
assert(status == 2 && size(F,1) == length(t));
mu = quantdiffObservationCurve(F, vars);
end
