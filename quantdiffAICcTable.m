function T = quantdiffAICcTable(rows,method1,nEff)
% Append likelihood and penalty columns while retaining the five legacy columns.
if nargin < 3, nEff = NaN; end
fitTerm = rows(:,3);
penalty = rows(:,4);
if method1 == 0 || method1 == 6
    k = rows(:,5);
    penalty = 2*k + 2*k.*(k+1)./(nEff-k-1);
    if method1 == 0
        offset = nEff*(log(2*pi)+1);
    else
        offset = 2*nEff;
    end
    fitTerm = fitTerm + offset;
    % Old workspaces may lack the informative sample size or use another convention.
    valid = isfinite(penalty) & abs(rows(:,4)-(offset+penalty)) <= 1e-10*max(1,abs(rows(:,4)));
    fitTerm(~valid) = NaN;
    penalty(~valid) = NaN;
end
T = array2table([rows fitTerm penalty], 'VariableNames', ...
    {'time','AICc','AICc part1','AICc part2','numparams','neg2_log_likelihood','complexity_penalty'});
end
