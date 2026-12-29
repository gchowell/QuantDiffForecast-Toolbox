function S = qdfTestBootstrap1918(mode)
%QDFTESTBOOTSTRAP1918 Check the QuantDiffForecast bootstrap safeguards.
% Place this file in the updated MATLAB code folder and run from that folder.
%
%   C = qdfTestBootstrap1918('controlled');  % forced outcomes, temporary files
%   S = qdfTestBootstrap1918('forecast');    % actual 1918 SEIR fit, B = 300
%
% The forecast uses a separate model name so ordinary quick-start files
% remain intact. A repeat replaces the previous test outputs. The toolbox
% runner closes open figures. Save any figures you want to keep first.
if nargin == 0, mode = 'controlled'; end
oldRng = rng;
restore = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(1,'twister');
root = fileparts(which('Run_Forecasting_ODEModel'));
assert(~isempty(root),'Run the test from the updated MATLAB code folder.');
for name = {'qdfBootstrapWindow','qdfBootstrapAudit','qdfBootstrapStatus', ...
        'qdfValidatedFit','qdfFitStatus','qdfCheckBootstrapFile','fit_model', ...
        'options_forecast_SEIR_flu1918_dist1_3'}
    assert(strcmp(fileparts(which(name{1})),root), ...
        'Missing file or mixed toolbox paths. Check which %s -all.',name{1});
end
switch lower(char(mode))
    case 'controlled'
        S = controlledChecks(root);
    case 'forecast'
        S = forecastCheck(root);
    otherwise
        error('Choose ''controlled'' or ''forecast''.');
end
end

function varargout = testOptions()
[varargout{1:15}] = options_forecast_SEIR_flu1918_dist1_3();
varargout{7}.name = 'SEIR-1918-QC';
varargout{15} = 0;
end

function S = forecastCheck(root)
global method1
[cad,~,~,dist,starts,B,model,p,v,~,H,W] = testOptions();
assert(method1==3 && dist==3 && B==300 && W==17 && H==10 && p.fixI0==1, ...
    'Use the shipped method 3 options with B=300, 17 calibration days and 10 forecast days.');
name = qdf_forecast_matname(cad,model.name,v,p.fixI0,method1,dist,1,1,W,H,1);
matPath = fullfile(root,'output',name);
csvPath = regexprep(strrep(matPath,'Forecast-ODEModel-','bootstrap-diagnostics-ODEModel-'), ...
    '[.]mat$','.csv');
fprintf('Running the 1918 forecast. Diagnostics will be saved in\n%s\n',csvPath);
try
    [~,~,~,curves,draws] = Run_Forecasting_ODEModel(@testOptions,1,1,W,H);
catch err
    if strcmp(err.identifier,'QuantDiffForecast:BootstrapFailed') && isfile(csvPath)
        fprintf('%s\n',fileread(csvPath));
    end
    rethrow(err);
end
cfg = qdfForecastConfig(model,p,qdfValidateSeries(v),method1,dist,starts,B);
S = qdfCheckBootstrapFile(matPath,cfg,false);
R = load(matPath,'bootstrapAccepted','Phatss_model1','numericalAudit','forecast2');
A = R.numericalAudit;
n = S.accepted;
assert(isfile(csvPath) && S.requested==B && S.originalConverged);
assert(n==nnz(R.bootstrapAccepted) && n==S.initiallyAccepted+S.recovered);
assert(n+S.unresolved==B && S.predictiveDraws==20*n);
assert(isequal(size(curves),[W+H n]) && isequal(size(draws),[W+H 20*n]));
assert(all(isfinite(curves(:))) && all(isfinite(draws(:))) && isequal(draws,R.forecast2));
assert(size(R.Phatss_model1,1)==n && all(isfinite(R.Phatss_model1(:))));
assert(isequal(R.bootstrapAccepted,A.bootstrapAccepted));
assert(isequal(R.bootstrapAccepted,cellfun(@(f) f.accepted,A.bootstrapFits)));
assert(all(cellfun(@(f) f.converged,A.bootstrapFits(R.bootstrapAccepted))));
assert(all(draws(1,:)==4),'First observation should stay fixed at four.');
fprintf('\n%s\n',fileread(csvPath));
fprintf('Verified %d x %d model curves and %d x %d predictive draws.\n', ...
    size(curves,1),size(curves,2),size(draws,1),size(draws,2));
point = A.originalFits{1};
if isfield(point,'parameters')
    fprintf('Point estimates    beta = %.5g    alpha = %.5g\n', ...
        point.parameters(1),point.parameters(end-1));
end
if S.retried > 0 || S.unresolved > 0
    fprintf('Retried dataset indices\n');
    disp(find(cellfun(@numel,A.bootstrapAttempts)>1));
    fprintf('Unresolved dataset indices\n');
    disp(find(~R.bootstrapAccepted));
end
fprintf('Forecast file\n%s\n',matPath);
end

function S = controlledChecks(root)
% Exercise the real retry, classification, compaction and release code with
% an injected solver. The synthetic curves below are only test fixtures.
D = load(fullfile(root,'input','curve-flu1918SF.txt'));
D = D(1:17,:);
assert(D(1,2)==4 && D(end,2)==58 && isequal(D(:,1),(0:16)'));
[~,~,~,~,~,~,model,p,v] = options_forecast_SEIR_flu1918_dist1_3();
v.window = struct('tstart',1,'firstObs',D(1,2));
p0 = [p.initial D(1,2) 1.7 1];
folder = tempname;
mkdir(folder);
cleanup = onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
% Test the exact default boundaries, including the original-fit gate.
counts = [300 299 297 296 285 284 0];
labels = {'PASS','PASS WITH WARNING','PASS WITH WARNING','REVIEW','REVIEW','FAIL','FAIL'};
for j = 1:numel(counts)
    test = qdfBootstrapStatus(1,300,counts(j),300-counts(j),0,true,p);
    assert(strcmp(test.status,labels{j}));
end
test = qdfBootstrapStatus(1,300,0,0,0,false,p);
assert(strcmp(test.status,'FAIL') && test.predictiveDraws==0);
% Two refits recover in every case. One needs the third attempt.
cases = [20 0; 100 1; 20 1; 20 2];
expected = {'PASS','PASS WITH WARNING','REVIEW','FAIL'};
for k = 1:size(cases,1)
    B = cases(k,1);
    lost = cases(k,2);
    id = 0;
    lastData = [];
    identical = true;
    [b,a] = qdfBootstrapWindow(D,p0,D(:,2),1,model,p,v,10,3,3,1.7,1, ...
        D(1,2),B,struct(),1,@controlledFit);
    s = a.bootstrapStatus;
    S(k) = s; %#ok<AGROW>
    assert(id==B && identical && s.recovered==2 && s.retried==2+lost);
    assert(strcmp(s.status,expected{k}) && s.accepted==B-lost && s.unresolved==lost);
    assert(isequal([a.bootstrapAttempts{1,2}.numstartpoints],[1 5 10]));
    assert(a.bootstrapAttempts{1,2}(3).expandedBudget);
    keep = true(1,B);
    keep(3:2+lost) = false;
    assert(isequal(a.bootstrapAccepted,keep));
    assert(isequal(b.objectives(:)',find(keep)));
    assert(isequal(size(b.draws),[27 20*s.accepted]) && all(isfinite(b.draws(:))));
    assert(isequal(size(b.states),[5 s.accepted]) && size(b.parameters,1)==s.accepted);
    assert(s.predictiveDraws==20*s.accepted*(k~=4));
    if k==4
        % The runner must stop before issuing any intervals or scores.
        name = 'Forecast-controlled.mat';
        path = fullfile(folder,name);
        blocked = false;
        try
            cfg = qdfForecastConfig(model,p,v,3,3,1,B);
            qdfBootstrapAudit(folder,{name},a,cfg);
        catch err
            if ~strcmp(err.identifier,'QuantDiffForecast:BootstrapFailed'), rethrow(err); end
            blocked = true;
        end
        assert(blocked && ~isfile(path) && isfile(fullfile(folder,'BootstrapAudit-controlled.mat')));
        assert(isfile(fullfile(folder,'bootstrap-diagnostics-controlled.csv')));
        refused = false;
        try
            qdfCheckBootstrapFile(path);
        catch err
            if ~strcmp(err.identifier,'QuantDiffForecast:BootstrapFailed'), rethrow(err); end
            refused = true;
        end
        assert(refused);
    end
    fprintf('%-18s %3d/%3d accepted   %d recovered   %d unresolved   %d draws released\n', ...
        s.status,s.accepted,B,s.recovered,s.unresolved,s.predictiveDraws);
end
fprintf('All controlled safeguard checks passed.\n');

    function [P,r,c,h,t,g,f,F1,F2,dg] = controlledFit(data,seed,starts,~,~,~,~,H)
        if starts==1
            id = id+1;
            lastData = data;
        else
            identical = identical && isequal(lastData,data);
        end
        if id==1 && starts==1
            error('qdfTestBootstrap1918:InjectedFailure','Deliberate first-attempt error.');
        end
        P = seed; g = seed; f = id; c = data(:,2); r = zeros(size(c));
        h = [c; repmat(c(end),H,1)];
        t = (0:numel(h)-1)';
        F2 = repmat(h,1,5); F1 = F2(1:numel(c),:);
        dg = struct('converged',true,'optimizerExitflag',1,'finalObjective',f, ...
            'LB',zeros(size(P)),'UB',1e6*ones(size(P)));
        if id==2 && starts<10
            dg.converged = false;
        elseif id==3 && lost>=1
            F2(end,1) = NaN;
        elseif id==4 && lost>=2
            P(1) = -1;
        end
    end
end
