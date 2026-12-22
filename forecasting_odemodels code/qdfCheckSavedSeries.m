function qdfCheckSavedSeries(path,expected,available)
%QDFCHECKSAVEDSERIES Check the saved slice before scoring or plotting.
% A joint fit has the same configuration for every series. A renamed file
% for a different response must fail even when the full data matrix agrees.
if nargin < 3, available = who('-file',path); end
if ~any(strcmp('forecastSeries',available))
    if size(expected.mapping,2)==1, return; end   % legacy single-series file
    error('QuantDiffForecast:unverifiedSeries', ...
        'Missing series metadata in %s. Regenerate this multi-series fit.',path);
end
S = load(path,'forecastSeries');
if ~isequaln(S.forecastSeries,expected)
    error('QuantDiffForecast:seriesMismatch', ...
        'Saved series does not match observation %d, state %d, fit_diff %d in %s.', ...
        expected.position,expected.fit_index,expected.fit_diff,path);
end
end
