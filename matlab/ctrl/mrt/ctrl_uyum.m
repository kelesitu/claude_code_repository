function m = ctrl_uyum(set)
%CTRL_UYUM  (mrt version) 'kesin' or 'matlab'; see matlab/ctrl/ctrl_uyum.m.
%
%   The mode is kept in the mrt context (ctrl_mluyum): the MEX gateway of
%   converted code sets it from MATLAB's ctrl_uyum on every call.
%
%   This file is converted to C with the Control glue (mrt_ctrlglue.c).

if nargin == 1
    if ischar(set)
        s = lower(strtrim(set));
        if strcmp(s, 'matlab')
            ctrl_mluyum(1);
        elseif strcmp(s, 'kesin')
            ctrl_mluyum(0);
        else
            error('ctrl:arg', 'ctrl_uyum: ''kesin'' or ''matlab'' is expected');
        end
    else
        ctrl_mluyum(double(~isempty(set) && set(1) ~= 0));
    end
end
if ctrl_mluyum()
    m = 'matlab';
else
    m = 'kesin';
end
end
