function qdfTestExampleDefaults()
%QDFTESTEXAMPLEDEFAULTS Check the shipped examples without fitting or writing files.
global method1
previous = method1;
cleanup = onCleanup(@() restoreMethod(previous)); %#ok<NASGU>

% Explicit list so users can keep their own options files in this folder.
% Options function, fitting method and noise code, calibration rows.
examples = {
    @options_fit,                                      3, 17
    @options_fit_SEIR1,                                1, 40
    @options_fit_SEIR_flu1918,                         0, 17
    @options_fit_SEIR_flu1918_dist1_0,                 0, 17
    @options_fit_SEIR_flu1918_dist1_1,                 1, 17
    @options_fit_SEIR_flu1918_dist1_3,                 3, 17
    @options_fit_SEIR_flu1918_PL_B,                    3, 17
    @options_fit_SEIR_flu1918_PL_C,                    3, 17
    @options_fit_SEIR_flu1918_PL_E,                    1, 17
    @options_fit_SEIR_flu1918_PL_F,                    3, 17
    @options_fit_SEIR_unreported_covid_spain_dist1_1,  1, 60
    @options_fit_SEIR_unreported_covid_spain_dist1_3,  3, 60
    @options_forecast,                                 3, 17
    @options_forecast_SEIR_flu1918,                    0, 17
    @options_forecast_SEIR_flu1918_dist1_0,            0, 17
    @options_forecast_SEIR_flu1918_dist1_1,            1, 17
    @options_forecast_SEIR_flu1918_dist1_3,            3, 17
    @options_forecast_SEIR_flu1918_IC,                 3, 17
    @options_forecast_EXP_flu1918_dist1_3,             3, 17
    @options_forecast_GGM_flu1918,                     0, 17
    @options_forecast_PII_EXPO_r_dist1_3,              3, 30
    @options_forecast_PII_EXPO_r_dist1_5,              5, 30
};
for k = 1:size(examples,1)
    opt = examples{k,1};
    name = func2str(opt);
    method1 = [];
    rolling = strcmp(name,'options_forecast_SEIR_flu1918_IC');
    expectedLast = 1;
    if rolling, expectedLast = 3; end
    expectedStarts = 10;
    if startsWith(name,'options_fit_SEIR_unreported'), expectedStarts = 20; end
    if startsWith(name,'options_forecast')
        [cad,~,~,dist,n,B,m,p,v,score,H,W,first,last,~] = opt();
        assert(score == 1 && H == 10, name);
        if W == 17, assert(qdfBaselineWindow(p) == 7, name); end
    else
        [cad,~,~,dist,n,B,m,p,v,W,first,last,~] = opt();
    end
    assert(isequal(method1,examples{k,2}) && dist == method1, name);
    assert(W == examples{k,3} && first == 1 && last == expectedLast, name);
    assert(B == 300 && n == expectedStarts, name);
    v = qdfValidateSeries(v);
    if rolling
        v.window = struct('priorCum',9);
        ic = quantdiffInitialConditions([p.initial 5],p,v);
        assert(ic(4) == 9 && ic(5) == 5 && abs(sum(ic(1:4))-p.initial(4)) < 1e-8, name);
    end
    free = strcmp(name,'options_fit_SEIR_flu1918_PL_F') || strcmp(name,'options_forecast_GGM_flu1918');
    observed = qdfBootstrapFirstObservation(p,4);
    assert(p.fixI0 == ~free && ((free && isempty(observed)) || (~free && isequal(observed,4))), name);
    accepted = [300 297 296 285 284];
    labels = {'PASS','PASS WITH WARNING','REVIEW','REVIEW','FAIL'};
    for j = 1:numel(accepted)
        s = qdfBootstrapStatus(1,B,accepted(j),B-accepted(j),0,true,p);
        assert(s.minAcceptance == .95 && s.reviewThreshold == .99 && strcmp(s.status,labels{j}), name);
    end
    cfg = qdfForecastConfig(m,p,v,method1,dist,n,B);
    [~,cfg.dataset] = fileparts(cad);
    configs.(name) = cfg;
end

% Compare the same snapshots the saved-forecast reader checks.
for prefix = {'options_fit','options_forecast'}
    key = prefix{1};
    flu = [key '_SEIR_flu1918'];
    assert(isequaln(configs.(key),configs.([flu '_dist1_3'])), key);
    assert(isequaln(configs.(flu),configs.([flu '_dist1_0'])), flu);
    for code = '01'
        other = [flu '_dist1_' code];
        assert(isequaln(rmfield(configs.(key),{'method','dist'}), ...
                        rmfield(configs.(other),{'method','dist'})), other);
    end
end
fprintf('Passed %d example presets, matched noise models and bootstrap safeguards.\n',size(examples,1));
end

function restoreMethod(previous)
global method1
method1 = previous;
end
