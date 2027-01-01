function curves=AddErrorStructure(yi,M,dist1,factor1,d)
%ADDERRORSTRUCTURE  Draw M noisy observation curves around a model curve.
%
%   curves = AddErrorStructure(yi, M, dist1, factor1, d)
%
%   yi       CUMULATIVE model curve; the mean of observation t is yi(t)-yi(t-1).
%            The first row of curves is yi(1) (see qdfObservationDraws.m for the
%            treatment of the first observation)
%   M        number of realizations (columns of curves)
%   dist1    0 normal, sd = factor1
%            1 Poisson
%            2 negative binomial, VAR = factor1*mean
%            3 negative binomial, VAR = mean + factor1*mean
%            4 negative binomial, VAR = mean + factor1*mean^2
%            5 negative binomial, VAR = mean + factor1*mean^d
%            6 Laplace, scale = factor1
%
%   Revised v2.2.0, as in AddErrorStructure.m of GrowthPredict:
%     * a negative binomial without over-dispersion (VAR <= mean, up to
%       rounding) is drawn as Poisson, its limit. It gave an infinite or
%       negative size parameter and NaN draws: dist1 = 2 with factor1 <= 1, or
%       methods 3 to 5 when alpha*mean^(d-1) is below rounding error;
%     * non-finite draws stop with an error instead of entering the bootstrap
%       data (fit_model.m rejected them one step later);
%     * an unsupported dist1 is an error (it returned zeros after the first row).
%   A zero count mean gives a deterministic zero without calling the
%   random number generator or computing a negative binomial size.

yi = yi(:);

curves = zeros(numel(yi),M);

increments = diff(yi);

for realization = 1:M

    yirData = zeros(numel(yi),1);
    yirData(1) = yi(1);

    % Existing distribution-specific calculations
    % Use increments(t-1) instead of repeatedly calculating:
    % yi(t)-yi(t-1)

    switch dist1

        case 0

            %Normal distribution
            for t=2:length(yi)
                lambda=normrnd(yi(t)-yi(t-1),factor1);
                yirData(t,1)=lambda;
            end

        case {1,2,3,4,5}
            for t=2:length(yi)
                mu = abs(increments(t-1));
                if mu == 0, continue; end   % yirData is initialized to zero
                switch dist1
                    case 1
                        yirData(t) = poissrnd(mu,1,1);
                    case 2
                        yirData(t) = localNegBin(mu,mu*factor1);
                    case 3
                        yirData(t) = localNegBin(mu,mu+mu*factor1);
                    case 4
                        yirData(t) = localNegBin(mu,mu+factor1*mu^2);
                    case 5
                        yirData(t) = localNegBin(mu,mu+factor1*mu^d);
                end
            end

        case 6 % Laplace distribution

            for t=2:length(yi)

                % Step 1: Generate uniform random numbers between -0.5 and 0.5
                U = rand(1, 1) - 0.5;

                % Step 2: Apply the inverse CDF of the Laplace distribution
                lambda = abs(yi(t) - yi(t-1));  % Location parameter (e.g., difference between observations)
                b = factor1;             % Scale parameter

                % Calculate the Laplace-distributed random variable using the inverse CDF

                yirData(t,1)=lambda - b * sign(U) .* log(1 - 2 * abs(U));
            end

        otherwise
            error('QuantDiffForecast:AddErrorStructure:UnsupportedDist', ...
                'dist1 = %g is not supported; use 0 to 6.', dist1);

    end


    curves(:,realization) = yirData;
end

if any(~isfinite(curves(:)))
    error('QuantDiffForecast:AddErrorStructure:InvalidDraws', ...
        ['Non-finite draws were generated (dist1 = %g, factor1 = %g). ' ...
        'Check the fitted curve and the noise parameters.'], dist1, factor1(1));
end

end


function x=localNegBin(mean1,var1)
% One negative binomial draw with the given mean and variance. Without
% over-dispersion (VAR <= mean, up to rounding) the limit is Poisson. In every
% other case p1, r1 and the call of nbinrnd are those of earlier versions.
if ~(var1 > mean1*(1+1e-10))
    x=poissrnd(mean1,1,1);
else
    p1=mean1/var1;
    r1=mean1*p1/(1-p1);
    x=nbinrnd(r1,p1,1,1);
end
end
