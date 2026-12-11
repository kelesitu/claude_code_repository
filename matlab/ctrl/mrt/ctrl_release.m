function r = ctrl_release(set)
%CTRL_RELEASE  (mrt version) MATLAB release whose definitions the ctrl
%   results follow; see matlab/ctrl/ctrl_release.m.
%
%   The release is kept in the mrt context (ctrl_mlrelease): the MEX
%   gateway of converted code sets it to the running MATLAB release.
%
%   This file is converted to C with the Control glue (mrt_ctrlglue.c).

if nargin == 1
    if isempty(set)
        ctrl_mlrelease([]);
    elseif ischar(set)
        ctrl_mlrelease(parse_release(set));
    else
        ctrl_mlrelease(double(set));
    end
end
r = ctrl_mlrelease();
end

function r = parse_release(s)
s = upper(strtrim(s));
if ~isempty(s) && s(1) == 'R'
    s = s(2:end);
end
if numel(s) ~= 5 || ~all(isstrprop(s(1:4), 'digit')) || ~any(s(5) == 'AB')
    error('ctrl:arg', 'ctrl_release: a release such as ''R2021b'' is expected');
end
r = str2double(s(1:4)) + 0.5 * (s(5) == 'B');
end
