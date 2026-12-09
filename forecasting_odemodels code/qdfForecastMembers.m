function members = qdfForecastMembers(optionsHandles, fitIdx, basePath)
% Resolve effective options once and catch ambiguous filenames before running.
global method1
members = cell(size(optionsHandles));
keys = cell(size(optionsHandles));
for k = 1:numel(optionsHandles)
    [cad,disease,datatype,dist,starts,B,model,params,vars] = optionsHandles{k}();
    if method1 > 0, dist = method1; end
    if ~endsWith(cad,'.txt','IgnoreCase',true), cad = [char(cad) '.txt']; end
    cfg = qdfForecastConfig(model,params,vars,method1,dist,starts,B);
    idx = vars.fit_index(fitIdx);
    % All members are compared at the same origin, length and horizon.
    keys{k} = qdf_forecast_matname(cad,model.name,idx,params.fixI0,method1,dist,1,1,1,1);
    previous = find(strcmp(keys(1:k-1),keys{k}),1);
    if ~isempty(previous) && ~isequaln(cfg,members{previous}.config)
        error('QuantDiffForecast:forecastCollision', ...
            'Different configurations share a forecast filename. Give each a distinct model.name.');
    end
    members{k} = struct('cad',cad,'disease',disease,'datatype',datatype,'dist',dist, ...
        'method',method1,'modelName',model.name,'index',idx,'params',params,'config',cfg, ...
        'data',load(fullfile(basePath,'input',cad)));
end
end
