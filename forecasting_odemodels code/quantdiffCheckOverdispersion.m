function [flagged, phi, info] = quantdiffCheckOverdispersion(ydata, fitcurve, numCurveParams, nSeries, fixI0, window, level)
%QUANTDIFFCHECKOVERDISPERSION  Warn when counts are more variable than a Poisson fit allows.
%
%   [flagged, phi, info] = quantdiffCheckOverdispersion(ydata, fitcurve, numCurveParams, nSeries, fixI0)
%   [...] = quantdiffCheckOverdispersion(..., window, level)
%
%   A Poisson likelihood (method1 = 1) assumes VAR = mean. When the data are
%   more variable than that, the estimates of the curve are still valid, but
%   the bootstrap datasets are drawn with Poisson noise, so the refits scatter
%   too little and every interval is too narrow, by about sqrt(phi) for
%   VAR = phi*mean. This function measures phi and issues one warning when the
%   Poisson assumption is not credible. It changes no result.
%
%   phi is the Pearson dispersion of the data around the fitted curve
%   (estimatePearsonDispersion.m),
%
%       phi = sum( (y_i - mu_i)^2 / mu_i ) / dof,   dof = n_used - numCurveParams,
%
%   which is near 1 for Poisson data. Under the Poisson model phi*dof is
%   approximately chi-square with dof degrees of freedom, so the fit is flagged
%   when
%
%       phi > chi2inv(level, dof) / dof          (level = 0.99 by default).
%
%   The threshold depends on the number of points because phi is itself noisy
%   in a short window: about 1.93 for dof = 18 and 1.52 for dof = 50. The
%   chi-square quantile is taken from gammaincinv, so no toolbox is needed.
%
%   A large phi can also come from a curve that does not follow the data (lack
%   of fit), which the statistic cannot tell from noise. Either way the Poisson
%   intervals are too narrow. sqrt(phi) is a guide to how much, not a
%   correction: phi is estimated from few points.
%
%   What the warning can detect. On Poisson data it appears in about 1% of the
%   fits, also at low counts (1.1% to 1.3% in simulations with fitted means
%   between 0.6 and 1500). With 17 observations it detects VAR = 6*mean in 99%
%   of the fits, VAR = 3*mean in about 80% and VAR = 2*mean in about 40%; with
%   60 observations in 100%, 100% and about 90%. No warning is therefore not
%   evidence that a Poisson model is adequate, least of all in a short window:
%   compare with a negative binomial fit (AICc) when in doubt.
%
%   ydata, fitcurve   stacked observations and fitted curve, one block of equal
%                     length per fitted series (as in the runners)
%   numCurveParams    estimated quantities of the CURVE: free model parameters
%                     and free initial values. For method1 = 1 this is the
%                     count returned by getAICc (there is no noise parameter)
%   nSeries           number of fitted series (default 1)
%   fixI0             1 -> the first point of each series is fixed to the data
%                     and is excluded (default 0)
%   window            window start, used in the message only (default NaN)
%   level             probability level of the threshold (default 0.99)
%
%   flagged   true when phi exceeds the threshold
%   phi       the Pearson dispersion (NaN when too few points are usable; the
%             fit is then not flagged)
%   info      struct of estimatePearsonDispersion with three more fields:
%             threshold, level and widthFactor = sqrt(phi), the factor by which
%             Poisson intervals are too narrow when VAR = phi*mean
%
%   Warning identifier: QuantDiffForecast:overdispersion.
%
% <============================================================================>
% < Author: Gerardo Chowell  ==================================================>
% <============================================================================>

if nargin < 4 || isempty(nSeries), nSeries = 1; end
if nargin < 5 || isempty(fixI0),   fixI0 = 0;   end
if nargin < 6 || isempty(window),  window = NaN; end
if nargin < 7 || isempty(level),   level = 0.99; end

if ~isscalar(level) || ~isreal(level) || ~(level > 0 && level < 1)
    error('QuantDiffForecast:overdispersionLevel', ...
        'The level of the over-dispersion check must be a number between 0 and 1.');
end

[phi, info] = estimatePearsonDispersion(ydata, fitcurve, numCurveParams, nSeries, fixI0);

threshold = NaN;
if info.dof >= 1
    % chi2inv(level, dof) = 2*gammaincinv(level, dof/2)
    threshold = 2 * gammaincinv(level, info.dof / 2) / info.dof;
end

flagged = isfinite(phi) && isfinite(threshold) && phi > threshold;

info.threshold = threshold;
info.level = level;
info.widthFactor = NaN;
if isfinite(phi) && phi > 0
    info.widthFactor = sqrt(phi);
end

if flagged
    where = '';
    if isscalar(window) && isfinite(window)
        where = sprintf('Window %g: ', window);
    end
    warning('QuantDiffForecast:overdispersion', ...
        ['%sthe counts are about %.1f times more variable than a Poisson model allows ' ...
         '(Pearson dispersion %.2f from %d points; above %.2f is unlikely for Poisson data). ' ...
         'The estimates are not affected, but the Poisson bootstrap intervals and prediction ' ...
         'intervals are too narrow, by a factor of about %.1f if the variance is %.1f times ' ...
         'the mean. Refit with a negative binomial likelihood (method1 = 3, 4 or 5).'], ...
        where, phi, phi, info.nUsed, threshold, info.widthFactor, phi);
end

end
