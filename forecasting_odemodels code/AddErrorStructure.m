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
%   The random numbers drawn in every other case are the same as before, so a
%   seeded run reproduces earlier results. An exactly zero mean is replaced by
%   0.001 for the negative binomial cases, as before.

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

        case 1

            %Poisson dist
            for t=2:length(yi)
                lambda=abs(yi(t)-yi(t-1));
                yirData(t,1)=poissrnd(lambda,1,1);
            end

        case 2

            % Negative binomial dist with VAR=factor*mean1;

            eps=0.001;
            for t=2:length(yi)
                lambda=abs(yi(t)-yi(t-1));
                mean1=lambda;
                if mean1==0
                    mean1=eps;
                end

                yirData(t,1)=localNegBin(mean1,mean1*factor1);

            end

            % Quasi Poisson distribution

            %             eps=0.001;
            %             for t=2:length(yi)
            %                 lambda=abs(yi(t)-yi(t-1)); % Mean of the Poisson distribution
            %                 phi = factor1;    % Dispersion parameter (> 1 for overdispersion)
            %
            %                 if lambda==0
            %                     lambda=eps;
            %                 end
            %
            %                 % Step 1: Generate Gamma distributed random effects
            %                 % The shape parameter of the Gamma distribution is 1/phi
            %                 % The scale parameter is lambda*phi
            %                 gamma_shape = 1 / phi;
            %                 gamma_scale = lambda * phi;
            %
            %                 gamma_samples = gamrnd(gamma_shape, gamma_scale, 1, 1);
            %
            %                 % Step 2: Generate Poisson samples with the adjusted mean
            %                 yirData(t,1) = poissrnd(gamma_samples);
            %
            %             end


        case 3
            % Negative binomial dist with parameter VAR= MEAN + alpha*MEAN
            eps1=0.001;
            for t=2:length(yi)
                lambda=abs(yi(t)-yi(t-1));
                mean1=lambda;
                if mean1==0     % guard against zero mean: mean1=0 gives var1=0,
                    mean1=eps1; % then p1=0/0=NaN and nbinrnd(NaN,NaN)=NaN
                end             % would enter the replicate data.
                yirData(t,1)=localNegBin(mean1,mean1+mean1*factor1);
            end

        case 4
            % Negative binomial dist with parameter VAR= MEAN +
            % alpha*MEAN^2

            eps1=0.001;
            for t=2:length(yi)
                lambda=abs(yi(t)-yi(t-1));
                mean1=lambda;
                if mean1==0     % guard against zero mean: mean1=0 gives var1=0,
                    mean1=eps1; % then p1=0/0=NaN and nbinrnd(NaN,NaN)=NaN
                end             % would enter the replicate data.
                yirData(t,1)=localNegBin(mean1,mean1+factor1*mean1^2);
            end

        case 5
            % Negative binomial dist with parameter VAR= MEAN +
            % alpha*MEAN^d

            eps1=0.001;
            for t=2:length(yi)
                lambda=abs(yi(t)-yi(t-1));
                mean1=lambda;
                if mean1==0     % guard against zero mean: mean1=0 gives var1=0,
                    mean1=eps1; % then p1=0/0=NaN and nbinrnd(NaN,NaN)=NaN
                end             % would enter the replicate data.
                yirData(t,1)=localNegBin(mean1,mean1+factor1*mean1^d);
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
