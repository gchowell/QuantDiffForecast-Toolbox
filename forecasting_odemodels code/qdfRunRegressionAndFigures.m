function qdfRunRegressionAndFigures()
%QDFRUNREGRESSIONANDFIGURES Run the MATLAB CI checks, then rebuild the gallery.
%   From the QuantDiffForecast code folder run qdfRunRegressionAndFigures
%   Save open figures first. The runners close them and replace matching
%   example results in output/. The eleven PNGs and score table go into
%   output/gallery/. No README images are replaced.
%
%   Requires MATLAB with Optimization Toolbox, Global Optimization Toolbox
%   and Statistics and Machine Learning Toolbox.

codeDir = fileparts(mfilename('fullpath'));
oldDir = pwd;
oldRng = rng;
oldVisible = get(groot,'defaultFigureVisible');
restore = onCleanup(@() restoreSession(oldDir,oldRng,oldVisible)); %#ok<NASGU>
cd(codeDir);
rehash;
set(groot,'defaultFigureVisible','off');
timer = tic;

fprintf('\n[1/5] Running shared MATLAB regression checks.\n');
rng(1,'twister');
qdfTestExampleDefaults();
qdfTestFreeModelParams();
qdfTestComparisonMasks();
qdfTestCountValidation();
qdfTestSavedComparison();
qdfTestBootstrap1918('controlled');
qdfTestBootstrapInitial();
qdfTestNoiseAndLikelihood();
qdfTestOverdispersionCheck();
qdfTestConditioningAndReuse();
qdfTestCompleteCoverage();
qdfTestSeriesIntegrity();
scores = qdfTestForecastScores();
requirePass(scores,10,'Forecast scores');
initial = qdfTestInitialConditions();
requirePass(initial,10,'Initial conditions');
testAICcLabels();
testBenchmarkPointScores();
testEnsembleWeightRules();
qdfTestAICcCompatibility();
qdfTestForecastInvariance();
testIssuedWIS();
testPointForecastMedians();

fprintf('\n[2/5] Running the three MATLAB smoke suites.\n');
rng(1,'twister');
R1 = qdfSmokeTest();
R2 = qdfSmokeTest2();
R3 = qdfSmokeTest3();
requirePass(R1,8,'Smoke suite 1');
requirePass(R2,10,'Smoke suite 2');
requirePass(R3,4,'Smoke suite 3');

fprintf('\n[3/5] Verifying the 300-refit 1918 forecast.\n');
S = qdfTestBootstrap1918('forecast');
disp(struct2table(S,'AsArray',true));
assert(S.originalConverged && strcmp(S.status,'PASS'), ...
    'The original fit or bootstrap safeguards did not pass.');
assert(S.requested == 300 && S.accepted == 300 && S.unresolved == 0, ...
    'The 1918 forecast requires all 300 bootstrap refits.');
assert(S.predictiveDraws == 6000,'Expected 6000 predictive draws.');

fprintf('\n[4/5] Checking prospective and multi-series CSV exports.\n');
testProspectiveForecastCSV();
testMultiSeriesExports();
fprintf('\nALL MATLAB REGRESSION TESTS PASSED.\n');

fprintf('\n[5/5] Rebuilding all eleven MATLAB gallery figures from fresh fits.\n');
gallery = fullfile(codeDir,'output','gallery');
make_readme_figures(true,gallery);
assert(isfile(fullfile(gallery,'matlab_gallery_scores.csv')), ...
    'The gallery score table was not written.');
fprintf('\nCompleted MATLAB tests and gallery in %.1f minutes.\n%s\n',toc(timer)/60,gallery);
end

function requirePass(results,minimum,name)
assert(iscell(results) && size(results,1) >= minimum && size(results,2) >= 2, ...
    '%s returned incomplete results.',name);
assert(all(strcmp(results(:,2),'PASS')),'%s failed. See the verdicts above.',name);
end

function restoreSession(folder,state,visibility)
set(groot,'defaultFigureVisible',visibility);
rng(state);
cd(folder);
end
