function R = qdfExampleComparisons(mode)
%QDFEXAMPLECOMPARISONS Compare 1918 forecasts on the same held-out days.
%   R = qdfExampleComparisons()  Run missing forecasts, then compare models
%   and initializations. Use a clean copy to reproduce seed 1 from scratch.
%   R = qdfExampleComparisons('gallery')  Score the existing gallery forecasts
%   without additional fits. Skip the window-specific model.
%
% Saved configurations and bootstrap audits are checked on reuse. A mismatch
% stops the run. Rerun the affected forecast before comparing it again.
if nargin < 1, mode = 'full'; end
mode = validatestring(mode,{'full','gallery'});
fullRun = strcmp(mode,'full');
% Octave with Tablicious can score saved members but lacks writetable.
% MATLAB exports both tables and the per-rule ensemble CSVs.
saveTables = ~exist('OCTAVE_VERSION','builtin');
previous = rng;
restore = onCleanup(@() rng(previous)); %#ok<NASGU>
nb = @options_forecast_SEIR_flu1918_dist1_3;
models = {@options_forecast_SEIR_flu1918_dist1_0, ...
          @options_forecast_SEIR_flu1918_dist1_1, nb};
labels = {'Gaussian','Poisson','Negative binomial'};
[~,~,~,~,~,~,~,~,~,~,H,W] = nb();
R.noise = quantdiffCompareForecasts(models,[1 W],H,'Labels',labels, ...
    'Baseline','flat','Seed',1,'Run',fullRun,'Save',saveTables,'Name','flu1918-noise');
% Methods 1 and 3 score the same counts and both condition on row one.
% Gaussian densities cannot enter the Akaike comparison with these models.
rules = {'equal','akaike','inverse_calibration_wis','softmax_calibration_wis'};
for k = 1:numel(rules)
    rule = rules{k};
    R.ensembles.(rule) = run_ensemble(models(2:3),labels(2:3),rule,W,H, ...
        ['flu1918-counts-' rule],'Plot',false,'Seed',1);
end
if fullRun
    % Each window starts at row 1. Override the IC example's rolling default.
    states = {nb,@options_forecast_SEIR_flu1918_IC};
    windows = [1 14; 1 W; 1 20];
    R.origins = quantdiffCompareForecasts(states,windows,H, ...
        'Labels',{'Quick start','Window-specific'},'Seed',1, ...
        'Baseline','flat','Run',true,'Save',saveTables,'Name','flu1918-origins');
end
end
