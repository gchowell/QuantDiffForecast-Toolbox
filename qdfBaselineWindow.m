function window = qdfBaselineWindow(params)
% Unit-indexed series have no implicit calendar frequency.
window = 1;
if isfield(params,'baselineWindow') && ~isempty(params.baselineWindow)
    window = params.baselineWindow;
end
validateattributes(window,{'numeric'},{'scalar','integer','positive','finite'});
end
