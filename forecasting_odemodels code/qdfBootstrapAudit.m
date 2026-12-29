function qdfBootstrapAudit(outputDir, memberNames, numericalAudit, forecastConfig)
%QDFBOOTSTRAPAUDIT Write one row per window before releasing any estimates.
% A failed run leaves the last good results intact. A paired failure record
% blocks their reuse until a successful rerun replaces the result file.
bootstrapStatus = numericalAudit.bootstrapStatus(end);
bootstrapAccepted = numericalAudit.bootstrapAccepted(end,:);
s = bootstrapStatus;
stem = regexprep(memberNames{1},'^Forecast-','');
[~,stem] = fileparts(stem);
if startsWith(stem,'results_')
    stem = sprintf('%s_t%d',stem,s.window);
end
csvPath = fullfile(outputDir,['bootstrap-diagnostics-' stem '.csv']);
if strcmp(s.status,'FAIL')
    for j = 1:numel(memberNames)
        path = fullfile(outputDir,['BootstrapAudit-' regexprep(memberNames{j},'^Forecast-','')]);
        save(path,'numericalAudit','bootstrapStatus','bootstrapAccepted','forecastConfig','-mat');
    end
end
% A simple numeric/status record also works in GNU Octave without table().
fid = fopen(csvPath,'w');
if fid < 0, error('QuantDiffForecast:BootstrapAudit','Cannot write %s.',csvPath); end
clean = onCleanup(@() fclose(fid));
fprintf(fid,['window,requested,initiallyAccepted,retried,recovered,accepted,unresolved,' ...
    'acceptanceRate,status,minAcceptance,reviewThreshold,originalConverged,predictiveDraws\n']);
fprintf(fid,'%d,%d,%d,%d,%d,%d,%d,%.15g,%s,%.15g,%.15g,%d,%d\n', ...
    s.window,s.requested,s.initiallyAccepted,s.retried,s.recovered,s.accepted,s.unresolved, ...
    s.acceptanceRate,s.status,s.minAcceptance,s.reviewThreshold,s.originalConverged,s.predictiveDraws);
clear clean
message = sprintf(['Window %d: %s. %d of %d accepted, %d recovered after retry, ' ...
    '%d unresolved, %d predictive draws. See %s.'],s.window,s.status,s.accepted, ...
    s.requested,s.recovered,s.unresolved,s.predictiveDraws,csvPath);
if strcmp(s.status,'FAIL')
    if ~s.originalConverged
        last = numericalAudit.originalAttempts{end}(end);
        message = sprintf('%s Original fit rejected (%s). %s',message,last.reason,last.message);
    end
    error('QuantDiffForecast:BootstrapFailed','%s Results withheld. Audit saved in %s.',message,path);
elseif strcmp(s.status,'PASS')
    fprintf('%s\n',message);
else
    if strcmp(s.status,'REVIEW'), message = [message ' Results are provisional.']; end
    warning('QuantDiffForecast:BootstrapAcceptance','%s Intervals use accepted refits only.',message);
end
end
