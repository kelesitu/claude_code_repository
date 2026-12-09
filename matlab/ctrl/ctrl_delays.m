function [sys0, d] = ctrl_delays(sys)
%CTRL_DELAYS  Time delays of a model and its delay-free part.
%
%   [sys0, d] = ctrl_delays(sys)
%
%   d.Ti  : InputDelay (nu-by-1), d.To : OutputDelay (ny-by-1),
%   d.Tio : IODelay (ny-by-nu, tf/zpk), d.tau : internal delays (ss);
%   d.Ts  : sample time. sys0 has no delays: for tf/zpk the same model
%   without them, for ss the model H of getDelayModel (sys = lft(H,
%   diag(exp(-tau s))) without the input and output delays), so that
%   sys = diag(exp(-To s)) * lft(sys0, diag(exp(-tau s))) * diag(exp(-Ti s))
%   (tf/zpk: entry (i,j) also times exp(-Tio(i,j) s)).

[ny, nu] = size(sys);
d = struct('Ti', zeros(nu, 1), 'To', zeros(ny, 1), 'Tio', zeros(ny, nu), ...
    'tau', zeros(0, 1), 'Ts', sys.Ts);
sys0 = sys;
if ~any(strcmp(class(sys), {'ss', 'tf', 'zpk', 'genss', 'uss'})) || ~delayed(sys)
    return;
end
if ~any(strcmp(class(sys), {'ss', 'tf', 'zpk'}))
    error('ctrl:unsupported', '%s models with time delays are not supported', class(sys));
end
d.Ti = double(sys.InputDelay(:));
d.To = double(sys.OutputDelay(:));
sys0.InputDelay = zeros(nu, 1);
sys0.OutputDelay = zeros(ny, 1);
if isa(sys, 'ss')
    if ~isempty(sys0.InternalDelay)
        [H, tau] = getDelayModel(sys0);
        d.tau = double(tau(:));
        sys0 = H;
    end
else
    d.Tio = double(sys.IODelay);
    sys0.IODelay = zeros(ny, nu);
end
end

function tf = delayed(sys)
try
    tf = logical(hasdelay(sys));
catch
    tf = false;                 % no hasdelay (no delay properties)
end
end
