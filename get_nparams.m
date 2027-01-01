function numparams = get_nparams(method1, dist1, params_num, nFreeInitial)
%GET_NPARAMS Estimated model, initial-state and observation parameters.
% params_num is the count from nnz(qdfFreeModelParams(params)).
% nFreeInitial is a count, including one slot per estimated initial state.
% dist1 selects bootstrap noise only. The fitting method determines AICc.
numparams = params_num + nFreeInitial;
switch method1
    case {0, 3, 4, 6}
        % Gaussian variance, negative-binomial dispersion or Laplace scale.
        numparams = numparams + 1;
    case 5
        % Negative-binomial dispersion and variance exponent.
        numparams = numparams + 2;
end
end
