function [members,selection] = qdfForecastMembers(optionsHandles, fitIdx, basePath)
% Resolve effective options once and catch ambiguous filenames before running.
global method1
members = cell(size(optionsHandles));
keys = cell(size(optionsHandles));
for k = 1:numel(optionsHandles)
    [cad,disease,datatype,dist,starts,B,model,params,vars] = optionsHandles{k}();
    if method1 > 0, dist = method1; end
    if ~endsWith(cad,'.txt','IgnoreCase',true), cad = [char(cad) '.txt']; end
    vars = qdfValidateSeries(vars);
    series = qdfSeriesInfo(vars,fitIdx);
    cfg = qdfForecastConfig(model,params,vars,method1,dist,starts,B);
    % All members are compared at the same origin, length and horizon.
    keys{k} = qdf_forecast_matname(cad,model.name,vars,params.fixI0,method1,dist,1,1,1,1,fitIdx);
    previous = find(strcmp(keys(1:k-1),keys{k}),1);
    if ~isempty(previous) && ~isequaln(cfg,members{previous}.config)
        error('QuantDiffForecast:forecastCollision', ...
            'Different configurations share a forecast filename. Give each a distinct model.name.');
    end
    data = load(fullfile(basePath,'input',cad));
    if size(data,2) ~= 1 + numel(vars.fit_index)
        error('QuantDiffForecast:SeriesCount', ...
            'Each observation column of %s needs one entry in vars.fit_index.',cad);
    end
    members{k} = struct('cad',cad,'disease',disease,'datatype',datatype,'dist',dist, ...
        'method',method1,'modelName',model.name,'index',series.fit_index,'series',series, ...
        'params',params,'config',cfg,'data',data);
end
if nargout > 1
    % Joint files use the first model's state and flag, even if a different
    % member is the only one with more than one response.
    multi = any(cellfun(@(m) ~isempty(m.series.suffix),members(:)));
    selection = qdfSeriesInfo(members{1}.config.vars,fitIdx,multi);
end
end
