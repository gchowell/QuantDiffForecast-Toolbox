function [objfunction, scoringCurve] = quantdiffObjectiveValue(fitcurve, observations, method1, alpha, d, nSeries, fixI0, checked)
%QUANTDIFFOBJECTIVEVALUE Score a supplied curve without another ODE solve.
% Omit data-only likelihood constants. A zero count mean is a point mass
% at zero. An impossible observation returns Inf for scalar searches and
% is rejected by parameterSearchODE when accepting the fitted solution.

if ~isvector(fitcurve) || ~isvector(observations) || ...
        isempty(fitcurve) || numel(fitcurve) ~= numel(observations) || ...
        ~isreal(fitcurve) || ~isreal(observations) || ...
        any(~isfinite(fitcurve(:))) || any(~isfinite(observations(:)))
    error('QuantDiffForecast:InvalidScoreInput', ...
        'A score requires matching finite real observation and curve vectors.');
end
yfit = fitcurve(:);
ydata = observations(:);
if nargin < 8, checked = false; end
if ~checked && any(method1 == [1 3 4 5]) && any(ydata < 0)
    error('QuantDiffForecast:InvalidScoreInput','Count observations must be nonnegative.');
end
if nargin >= 7 && fixI0
    keep = qdfInformativeRows(numel(ydata), nSeries, true);
    yfit = yfit(keep);
    ydata = ydata(keep);
end
if nargout > 1
    scoringCurve = yfit;
end
if any(method1 == [1 3 4 5])
    if any(yfit < 0)
        error('QuantDiffForecast:InvalidScoreInput','Count means must be nonnegative.');
    end
    if ~checked && any(ydata ~= floor(ydata))
        error('QuantDiffForecast:InvalidCount','Expected integer observations.');
    end
    if method1 ~= 1
        if ~isscalar(alpha) || ~isreal(alpha) || ~isfinite(alpha) || alpha < 0
            error('QuantDiffForecast:InvalidDispersion','Dispersion must be finite and nonnegative.');
        end
        if alpha == 0, method1 = 1; end  % exact Poisson limit
    end
    zero = yfit == 0;
    if any(ydata(zero) > 0)
        objfunction = Inf;
        return
    end
    if any(zero)
        yfit = yfit(~zero);
        ydata = ydata(~zero);
    end
end

switch method1
    case 0
        objfunction = sum((ydata-yfit).^2);

    case 1
        objfunction = -sum(ydata.*log(yfit)-yfit);

    case {3,4,5}
        % VAR = mu + alpha*mu^d. Only method 5 estimates d.
        if method1 == 3, d = 1; elseif method1 == 4, d = 2; end
        % Same likelihood as before, with size m = (1/alpha)*yfit.^(2-d) and
        % odds v = alpha*yfit.^(d-1), evaluated in logs (v2.2.0). The former form,
        %   gammaln(y+m) - gammaln(m) + ydata.*log(v) - (ydata+m).*log(1+v),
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
        % Avoid Inf * log1p(0) when the size exceeds floating-point range.
        limit = logSize > log(realmax);
        terms(limit) = ydata(limit).*log(yfit(limit)) - yfit(limit);
        other = ~large;
        large = large & ~limit;
        mL = exp(logSize(large));
        y = ydata(large);
        correction = (mL+y-0.5).*log1p(y./mL) - y + (1./(mL+y) - 1./mL)/12;
        v = exp(logOdds(large));
        ratio = ones(size(v)); nz = v~=0;
        ratio(nz) = log1p(v(nz))./v(nz);
        terms(large) = correction + y.*log(yfit(large)) - y.*log1p(v) - yfit(large).*ratio;
        % Sizes up to 1e4: log-gammas, keeping log(size) even if the size underflows.
        lm = logSize(other); m = exp(lm); x = logOdds(other); y = ydata(other);
        rising = zeros(size(m)); pos = y>0;
        rising(pos) = gammaln(m(pos)+y(pos)) - gammaln(1+m(pos)) + lm(pos);
        soft = log1p(exp(-abs(x)));
        terms(other) = rising - ydata(other).*(max(-x,0)+soft) - m.*(max(x,0)+soft);

        objfunction = -sum(terms);

    case 6
        objfunction = sum(abs(ydata-yfit));

    otherwise
        error('QuantDiffForecast:UnsupportedMethod', ...
            'Supported estimation methods are 0, 1, 3, 4, 5 and 6.');

end

if ~isscalar(objfunction) || ~isreal(objfunction) || ~isfinite(objfunction)
    error('QuantDiffForecast:InvalidObjective', ...
        'The returned parameters do not give a finite real objective.');
end
end
