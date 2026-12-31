function mask = qdfFreeModelParams(params)
%QDFFREEMODELPARAMS Model coordinates that can vary in the original fit.
% Count initial states and error terms separately with get_nparams.
% A fit that reaches one end of a nonzero interval still costs a parameter.
% A temporary profile pin does not change the original model dimension.
mask = (params.fixed(:)' == 0) & (params.UB(:)' > params.LB(:)');
end
