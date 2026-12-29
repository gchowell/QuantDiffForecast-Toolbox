function qdfClearBootstrapFailure(resultPath)
%QDFCLEARBOOTSTRAPFAILURE Remove a failed-run marker only after successful save.
[folder,name,ext] = fileparts(resultPath);
marker = fullfile(folder,['BootstrapAudit-' regexprep(name,'^Forecast-','') ext]);
if isfile(marker), delete(marker); end
end
