function [sys0, d] = ctrl_delays(sys)
%CTRL_DELAYS  (mrt version) time delays of a model and its delay-free part.
%
%   [sys0, d] = ctrl_delays(sys) as matlab/ctrl/ctrl_delays.m, read from
%   the ctrl data of the object (the field delay; ss: the data are H of
%   getDelayModel, so sys0 is H).
%
%   This file is converted to C with the Control glue (mrt_ctrlglue.c);
%   MATLAB uses matlab/ctrl/ctrl_delays.m.

sys0 = sys;
if ~isobject(sys)
    [ny, nu] = size(sys);
    d = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', zeros(ny, nu), ...
        'tau', zeros(0, 1), 'Ts', 0);
    return;
end
[p, m] = ctrl_odata(sys);
[ny, nu] = ctrl_dims(p);
if isfield(p, 'M')
    Ts = p.M.Ts;
else
    Ts = p.Ts;
end
d = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', zeros(ny, nu), ...
    'tau', zeros(0, 1), 'Ts', Ts);
if ~any(strcmp(class(sys), {'ss', 'tf', 'zpk', 'genss', 'uss'})) || ~hasdelay(sys)
    return;
end
if ~any(strcmp(class(sys), {'ss', 'tf', 'zpk'}))
    error('ctrl:unsupported', '%s models with time delays are not supported', class(sys));
end
q = p.delay;
d.Ti = double(q.Ti(:));
d.To = double(q.To(:));
if strcmp(class(sys), 'ss')
    d.tau = double(q.tau(:));
else
    d.Tio = double(q.Tio);
end
sys0 = ctrl_onew(class(sys), rmfield(p, 'delay'), m);
end
