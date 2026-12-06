function testEnsembleWeightRules()
% Matched three-member fixture with distinct scores and unequal draw counts.
aicc = [2;6;4];
getWeights = @(code,wis) ensembleWeights(code,aicc,wis);
wis = [1;2;4];
soft = exp(-wis/2);
expected = [[4;2;1]/7 soft/sum(soft)];
rules = {'inverse_calibration_wis','softmax_calibration_wis'};
curves = {[1 1],10,[20 20 20]};
expectedQuantiles = [1 10];
for k=1:2
    w = getWeights(rules{k},wis);
    w = w(:);
    assert(max(abs(w-expected(:,k)))<1e-14);
    scaled = getWeights(k+1,wis*100);
    assert(max(abs(w-scaled(:)))<1e-14);
    actual = getensemble_linearpool_from_curves(w,curves{:},'ProbsOut',0.56,'Nens',0);
    assert(abs(actual-expectedQuantiles(k))<1e-12);
    file = [tempname '.csv'];
    clean = onCleanup(@() delete(file));
    writeEnsembleWeights(file,{'first','second','third'},k+1,w,aicc,wis);
    fid = fopen(file,'rt');
    rows = textscan(fid,'%s%f%s%f%f%f','Delimiter',',','HeaderLines',1);
    fclose(fid);
    assert(all(strcmp(rows{3},rules{k})) && max(abs(rows{4}-expected(:,k)))<1e-14);
    clear clean
end
assert(max(abs(getWeights('equal',wis)-1/3))<1e-14);
assert(isequal(getWeights('akaike',wis),getWeights(1,wis)));
assert(max(abs(getWeights(3,wis*0+4)-1/3))<1e-14);
failed = false;
try, getWeights(3,[NaN;1;2]); catch, failed=true; end
assert(failed);
boundary = getensemble_linearpool_from_curves([0.5014 0.4986],1:100,1:100,'ProbsOut',0.99,'Nens',0);
assert(boundary==99);
end
