function m = ctrl_uyum(set)
%CTRL_UYUM  Control results: the ctrl library's own or MATLAB's procedure.
%
%   m = ctrl_uyum()           current mode: 'kesin' or 'matlab'
%   ctrl_uyum('matlab')       follow MATLAB's procedure where the ctrl
%                             library computes a more accurate result
%   ctrl_uyum('kesin')        the ctrl library's own results (default)
%
%   Where the two differ:
%     stepinfo(sys)  'kesin': characteristics of the exact step response;
%                    'matlab': on MATLAB's time grid (as stepinfo(sys,
%                    'Method', 'grid'); MATLAB's grid can be off by a few
%                    percent, e.g. on lightly damped or stiff models)
%   An explicit 'Method' in the call wins over the mode.
%
%   'matlab' is meant for comparing converted code with MATLAB
%   (ip_karsilastir); 'kesin' for production. The mode holds in this MATLAB
%   session (each parfor worker has its own) and is passed to MEX files of
%   converted code on every call.

persistent cur
if isempty(cur)
    cur = 'kesin';
end
if nargin == 1
    if isnumeric(set) || islogical(set)
        if ~isempty(set) && set(1)
            set = 'matlab';
        else
            set = 'kesin';
        end
    end
    s = lower(strtrim(char(set)));
    if ~any(strcmp(s, {'kesin', 'matlab'}))
        error('ctrl:arg', 'ctrl_uyum: ''kesin'' or ''matlab'' is expected');
    end
    cur = s;
end
m = cur;
end
