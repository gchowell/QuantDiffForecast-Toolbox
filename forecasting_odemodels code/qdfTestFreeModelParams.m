function qdfTestFreeModelParams()
%QDFFREEMODELPARAMS Check equal bounds, sample size, AICc and Gaussian scale.
% Runs in MATLAB and Octave without MultiStart. With p=1 the GGM has the
% closed-form solution C(t) = C(0)*exp(r*t), so only a scalar search is needed.
p.fixed = [0;0;1];
p.LB = [0,1,5];
p.UB = [2,1,8];
p.initial = [2,1,6];
assert(isequal(qdfFreeModelParams(p),logical([1 0 0])));
methods = [0 1 3 4 5 6];
extras = [1 0 1 1 2 1];
for j = 1:numel(methods)
    m = methods(j);
    for initial = 0:2
        k = 1 + initial + extras(j);
        assert(get_nparams(m,m,nnz(qdfFreeModelParams(p)),initial) == k);
        [~,~,~,actual] = getAICc(m,m,nnz(qdfFreeModelParams(p)),initial,20,16);
        assert(actual == k);
    end
end

src = fileparts(mfilename('fullpath'));
data = load(fullfile(src, 'input', 'curve-flu1918SF.txt'));
y = data(1:17,2);
t = data(1:17,1)-data(1,1);
v = struct('fit_index',1,'fit_diff',1);
objective = @(r) quantdiffObjectiveValue( ...
    quantdiffObservationCurve(y(1)*exp(r*t),v),y,0,0,0,1,true);
[~,sse] = fminbnd(objective,0.001,2,optimset('TolX',1e-11));
n = quantdiffEffectiveN(numel(y),1,true);
assert(n == 16 && abs(sse-903.04157) < 0.01);
for flag = [0 1]
    p.fixed = [0 flag];
    p.LB = [0.001 1-flag*0.99];
    p.UB = [2 1];
    p.initial = [0.3 1];
    cfg = qdfForecastConfig(struct(),p,struct('initial',y(1)),0,0,2,3);
    assert(isfield(cfg,'freeModel') == (flag == 0));
    [a,~,~,k] = getAICc(0,0,nnz(qdfFreeModelParams(p)),0,sse,n);
    sigma = sqrt(sse/(n-(k-1)));
    assert(k == 2 && abs(a-114.85999) < 0.001 && abs(sigma-7.75904) < 0.001);
end
fprintf('Free parameter checks passed. GGM k=%d, AICc=%.5f, SD=%.5f.\n',k,a,sigma);
end
