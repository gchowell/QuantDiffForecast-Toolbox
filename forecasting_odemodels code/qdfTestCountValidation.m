function qdfTestCountValidation
% Validate count observations in MATLAB or GNU Octave without extra packages.
% Two series with fixed initial states, two pending targets and a later
% invalid observation. The helper checks only the requested horizon.
data = [10 .5 .2; 11 2 1; 12 NaN 0; 13 5 NaN; 14 3 1.25];
for method = [1 3 4 5]
    validate = @(x,f,h) quantdiffCheckNegativeData(method,x,1:2,mfilename,f,h,10);
    validate(data,true,2);
    expectError(@() validate(data,false,2),'InvalidCount','row 11 (time 10), series 1: 0.5');
    expectError(@() validate(data,true,3),'InvalidCount','row 15 (time 14), series 2: 1.25');
    expectError(@() quantdiffCheckNegativeData(method,data,1:3,mfilename,true,1), ...
        'InvalidCount','row 3 (time 12), series 1: NaN');
    x = data; x(2,2) = .75; % later rolling start already informative in the first window
    expectError(@() validate(x,true,2),'InvalidCount','series 1: 0.75');
    x = data; x(1,2) = -1;
    expectError(@() validate(x,true,2),'NegativeCounts','series 1: -1');
    x = data; x(3,3) = -2;
    expectError(@() validate(x,true,2),'NegativeCounts','series 2: -2');
    x(3,3) = Inf;
    expectError(@() validate(x,true,2),'InvalidCount','series 2: Inf');

    y = [.25;0;3;.1;5;6];
    mu = y + .25;
    assert(isfinite(quantdiffObjectiveValue(mu,y,method,.5,1.4,2,true)));
    assert(isfinite(quantdiffAICcCountAdjustment(method,y,2,true)));
    expectError(@() quantdiffObjectiveValue(mu,y,method,.5,1.4,2,false), ...
        'InvalidCount','integer observations');
    y(end) = 3.5;
    expectError(@() quantdiffObjectiveValue(mu,y,method,.5,1.4,2,true), ...
        'InvalidCount','integer observations');
    expectError(@() quantdiffAICcCountAdjustment(method,y,2,true), ...
        'InvalidCount','invalid count for aicc');
    % The noise-free profile experiment uses generated real-valued means.
    assert(isfinite(quantdiffObjectiveValue(mu,mu,method,.5,1.4,2,true,true)));
end
for method = [0 6]
    x = [0 2.8; 1 -1.5; 2 4.2];
    quantdiffCheckNegativeData(method,x,1:2,mfilename,false,1);
    assert(isfinite(quantdiffObjectiveValue([1.5;.81;4.2],x(:,2),method,0,1)));
end
fprintf('Count validation passed for methods 1, 3, 4, 5 and continuous controls 0, 6.\n');
end

function expectError(f,id,detail)
try
    f();
catch ME
    assert(strcmp(ME.identifier,['QuantDiffForecast:' id]),ME.message);
    assert(~isempty(strfind(lower(ME.message),lower(detail))),ME.message); %#ok<STREMP>
    return
end
error('Expected %s.',id);
end
