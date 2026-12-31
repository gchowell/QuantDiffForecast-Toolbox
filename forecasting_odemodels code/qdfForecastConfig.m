function cfg = qdfForecastConfig(model, params, vars, method, dist, starts, B)
% Snapshot of the options that produced the saved forecast. Exclude runtime
% window context and derived labels. Input observations are saved separately.
if isfield(params,'num'), params = rmfield(params,'num'); end
if isfield(params,'composite'), params = rmfield(params,'composite'); end
if isfield(vars,'num'), vars = rmfield(vars,'num'); end
if isfield(vars,'window'), vars = rmfield(vars,'window'); end
[~, solver] = quantdiffODEOptions(vars.initial);
% Version 3 requires a bootstrap acceptance audit and compacted, accepted draws.
cfg = struct('version',3,'method',method,'dist',dist,'starts',starts,'bootstrap',B, ...
    'model',snapshot(model),'params',snapshot(params),'vars',snapshot(vars),'solver',solver);
% Reject pre-correction forecasts only for models whose count has changed.
free = qdfFreeModelParams(params);
if any((params.fixed(:)' == 0) & ~free)
    cfg.freeModel = free;
end
end

function out = snapshot(value)
% Plain data survive MAT-file reloads. Callback text alone would lose closures.
if isa(value,'function_handle')
    f = functions(value);
    out = struct('functionName',func2str(value),'source','','workspace',[]);
    if ~isempty(f.file) && endsWith(f.file,'.m') && isfile(f.file)
        out.source = fileread(f.file);
    end
    if isfield(f,'workspace')
        out.workspace = snapshot(f.workspace);
    end
elseif isstruct(value)
    out = value;
    names = fieldnames(value);
    for j = 1:numel(value)
        for i = 1:numel(names)
            out(j).(names{i}) = snapshot(value(j).(names{i}));
        end
    end
elseif iscell(value)
    out = cellfun(@snapshot,value,'UniformOutput',false);
else
    out = value;
end
end
