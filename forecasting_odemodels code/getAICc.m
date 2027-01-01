function [AICc,part1,part2,numparams]=getAICc(method1,dist1,params_num,fixI0,fval,n,fvalAdjust)
% Optional 7th input fvalAdjust (count likelihoods, method1 = 1, 3, 4, 5): amount
% added to fval so that fval + fvalAdjust is the complete negative log-likelihood
% of the n observations, including the sum(log(y!)) term the fitting objective
% leaves out (see quantdiffAICcCountAdjustment). Compare these probability masses only
% with count likelihoods on the same observations. Methods 0 and 6 use densities.
% Omitted or empty -> 0, the former behaviour. Ignored for methods 0 and 6.

if nargin < 7 || isempty(fvalAdjust)
    fvalAdjust = 0;
end

% Share the count with the calibration-window size check.
numparams = get_nparams(method1, dist1, params_num, fixI0);

% The small-sample correction 2k(k+1)/(n-k-1) is only defined for n - k - 1 > 0,
% i.e. at most n - 2 estimated quantities. Fail clearly instead of returning an
% infinite or negative AICc.
if n-numparams-1 <= 0
    error('getAICc:tooFewData', ...
        'AICc needs at least k + 2 data points: n = %d, k = %d estimated quantities (k must be at most n - 2).', n, numparams);
end

switch method1
    
    case 0
        
        AICc= n*log(fval/n) + n*log(2*pi) + n + 2*numparams + (2*numparams*(numparams+1))/(n-numparams-1);
        
        part1= n*log(fval/n);
        
        part2= n*log(2*pi) + n + 2*numparams + (2*numparams*(numparams+1))/(n-numparams-1);
    
    case 6

        AICc= 2*n*log(2*fval/n) + 2*n + 2*numparams + (2*numparams*(numparams+1))/(n-numparams-1);
        
        part1 = 2*n*log(2*fval/n);
        
        part2=  2*n + 2*numparams + (2*numparams*(numparams+1))/(n-numparams-1);


    otherwise
        
        AICc=-2*(-(fval+fvalAdjust)) + 2*numparams + (2*numparams*(numparams+1))/(n-numparams-1);
        
        part1=-2*(-(fval+fvalAdjust));
        
        part2=2*numparams + (2*numparams*(numparams+1))/(n-numparams-1);

end

%method1

%fval

%n

%numparams
