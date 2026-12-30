function check_cvx(status)
% Check the CVX installation before a solve or its status after a solve.
%
%   check_cvx()
%   check_cvx(status)
%
% Inputs
%   status - Optional cvx_status returned by CVX. Omit it to check installation.
%
% Outputs
%   None
%
% An inaccurate solution raises a warning. A failed solve raises an error.

if nargin==0
    if exist('cvx_begin','file')==0
        error('PASS:MissingCVX','Install CVX and run cvx_setup, or use the native solver.');
    end
elseif ~strcmp(status,'Solved') && ~strcmp(status,'Inaccurate/Solved')
    error('PASS:CVX','CVX returned %s.',status);
elseif strcmp(status,'Inaccurate/Solved')
    warning('PASS:CVXAccuracy','CVX reported an inaccurate solution.');
end
end
