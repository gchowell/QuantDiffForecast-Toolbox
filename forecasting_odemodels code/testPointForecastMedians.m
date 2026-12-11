function testPointForecastMedians()
% Recompute point errors from the exported fields for a deliberately asymmetric example.
model = [5 6 7; 0 2 4; 5 6 7];
predictive = [-3 -1 1; -4 -2 1; 10 12 15];
obs = [1 3; 2 1; 3 4];
cal = obs(1,:);
[qc,qf] = computeQuantiles(cal,predictive,2);
raw = median(predictive,2);
T = addForecastMedians(table(raw,'VariableNames',{'median'}),median(model,2),false);
assert(isequal(T.predictive_median,[qc(:,12);qf(:,12)]));
assert(isequal(T.model_median,[6;2;6]));
assert(isequal(T.point_score_uses_model_median,0*ones(3,1)));
assert(isequal(T.point_forecast,[0;0;12]));
% Outputs are assigned here, outside the evalc string, and are not named mse or mae:
% a variable created inside evalc is unknown when MATLAB parses this file, so with the
% Deep Learning Toolbox installed mae(:,2) was read as a call to its function mae.
[~,~,~,~,~,~,~,mseF,maeF]=evalc('computeforecastperformance(cal,obs,T.predictive_median,predictive,2)');
err=obs(2:end,2)-T.point_forecast(2:end);
assert(max(abs(maeF(:,2)-cumsum(abs(err))./(1:2)'))<1e-12);
assert(max(abs(mseF(:,2)-cumsum(err.^2)./(1:2)'))<1e-12);
% A model's weight is shared by its draws. This 75/25 pool has unequal draw counts.
members = {struct('forecast1',[1 2 3;4 5 6]),struct('forecast1',[20;30])};
assert(isequal(qdfPooledModelMedian(members,[0.75 0.25],2),[2;5]));
assert(all(isnan(qdfPooledModelMedian({members{1},struct()},[0.75 0.25],2))));
assert(isequal(qdfPooledModelMedian({members{1},struct()},[1 0],2),[2;5]));
% Check the predictive pool using the same quantile path used by run_ensemble.
q = getensemble_linearpool_from_curves([0.75 0.25],[-3 -1 1;3 4 5],[20 21 22;30 31 32], ...
    'ProbsOut',0.5,'Nens',0);
E = addForecastMedians(table(q,'VariableNames',{'median'}),[2;5],false);
assert(isequal(E.point_forecast,[0;4]) && all(E.point_score_uses_model_median==0));
end
