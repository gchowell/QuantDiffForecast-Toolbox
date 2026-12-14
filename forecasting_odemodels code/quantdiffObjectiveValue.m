function [objfunction, scoringCurve] = quantdiffObjectiveValue(fitcurve, observations, method1, alpha, d, nSeries, fixI0)
%QUANTDIFFOBJECTIVEVALUE Score a supplied curve without another ODE solve.
% All six supported formulas are retained from parameterSearchODE, including:
%   * 0.001 replacement for exact zeros (also for LS and SAD);
%   * the existing gamma-term treatment of nonpositive observations;
%   * the existing parameter-independent likelihood constants being omitted.
% fitcurve itself is not modified. Invalid accepted scores raise an error;
% parameterSearchODE maps such errors to Inf for scalar optimizer calls only
% (fit_model then bounds it above every valid objective value).

if ~isvector(fitcurve) || ~isvector(observations) || ...
        isempty(fitcurve) || numel(fitcurve) ~= numel(observations) || ...
        ~isreal(fitcurve) || ~isreal(observations) || ...
        any(~isfinite(fitcurve(:))) || any(~isfinite(observations(:)))
    error('QuantDiffForecast:InvalidScoreInput', ...
        'A score requires matching finite real observation and curve vectors.');
end
yfit = fitcurve(:);
ydata = observations(:);
if sum(yfit) == 0
    error('QuantDiffForecast:ZeroCurve', ...
        'The original objective assigns a penalty to a zero-sum curve.');
end
if nargin >= 7 && fixI0
    keep = qdfInformativeRows(numel(ydata), nSeries, true);
    yfit = yfit(keep);
    ydata = ydata(keep);
end
yfit(yfit == 0) = 0.001;
yg = max(ydata,0);

switch method1

        case 0  %Least squares

            objfunction=sum((ydata-yfit).^2);


        case 1 % MLE for Poisson distribution (negative log-likelihood)

            objfunction=-sum(ydata.*log(yfit)-yfit);


        case 3  % MLE Negative binomial (negative log-likelihood) where sigma^2=mean+alpha*mean;

            % Vectorized log-likelihood using the identity
            %   sum_{j=0}^{y-1} log(j+m) = gammaln(y+m) - gammaln(m),
            % with m = yfit/alpha.
            m = yfit./alpha;
            sum1 = sum( gammaln(yg+m) - gammaln(m) ...
                        + ydata.*log(alpha) ...
                        - (ydata + m).*log(1+alpha) );

            objfunction=-sum1;

        case 4
            % MLE Negative binomial (negative log-likelihood) where sigma^2=mean+alpha*mean^2;

            % Vectorized via the same gammaln identity, with constant m = 1/alpha.
            m = 1/alpha;
            sum1 = sum( gammaln(yg+m) - gammaln(m) ...
                        + ydata.*log(alpha.*yfit) ...
                        - (ydata + m).*log(1+alpha.*yfit) );

            objfunction=-sum1;

        case 5
            % MLE Negative binomial (negative log-likelihood) where sigma^2=mean+alpha*mean^d;

            % Same likelihood as before, with size m = (1/alpha)*yfit.^(2-d) and
            % odds v = alpha*yfit.^(d-1), evaluated in logs (v2.2.0). The former form,
            %   gammaln(yg+m) - gammaln(m) + ydata.*log(v) - (ydata+m).*log(1+v),
            % subtracts two nearly equal log-gammas when m is large (alpha near its
            % lower bound, the Poisson limit): the error is about eps*m*log(m), 1e-5
            % for m = 1e10 and 1e-1 for m = 1e14.
            logOdds = log(alpha) + (d-1).*log(yfit);
            logSize = log(yfit)-logOdds;
            large = logSize > log(1e4);
            terms = zeros(size(yfit));
            % Size above 1e4: gammaln(m+y) - gammaln(m) - y*log(m) from Stirling's series,
            %   (m+y-1/2)*log1p(y/m) - y + (1/(m+y) - 1/m)/12,
            % whose next term is below 3e-15 for m > 1e4. No difference of large numbers.
            mL = exp(logSize(large));
            y = yg(large);
            correction = (mL+y-0.5).*log1p(y./mL) - y + (1./(mL+y) - 1./mL)/12;
            v = exp(logOdds(large));
            ratio = ones(size(v)); nz = v~=0;
            ratio(nz) = log1p(v(nz))./v(nz);
            terms(large) = correction + y.*log(yfit(large)) - y.*log1p(v) - yfit(large).*ratio;
            % Sizes up to 1e4: log-gammas, keeping log(size) even if the size underflows.
            lm = logSize(~large); m = exp(lm); x = logOdds(~large); y = yg(~large);
            rising = zeros(size(m)); pos = y>0;
            rising(pos) = gammaln(m(pos)+y(pos)) - gammaln(1+m(pos)) + lm(pos);
            soft = log1p(exp(-abs(x)));
            terms(~large) = rising - ydata(~large).*(max(-x,0)+soft) - m.*(max(x,0)+soft);

            objfunction=-sum(terms);

        case 6

           objfunction=sum(abs(ydata-yfit));


        otherwise
            error('QuantDiffForecast:UnsupportedMethod', ...
                'Supported estimation methods are 0, 1, 3, 4, 5 and 6.');

    end

if ~isscalar(objfunction) || ~isreal(objfunction) || ~isfinite(objfunction)
    error('QuantDiffForecast:InvalidObjective', ...
        'The returned parameters do not give a finite real objective.');
end
if nargout > 1
    scoringCurve = yfit;
end
end
