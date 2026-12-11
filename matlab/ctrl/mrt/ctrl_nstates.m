function n = ctrl_nstates(p)
%CTRL_NSTATES  (mrt) number of states of ss or genss/uss ctrl data.
%
%   Part of the Control glue (mrt_ctrlglue.c).

if isfield(p, 'M')
    n = size(p.M.A, 1);
elseif isfield(p, 'A')
    n = size(p.A, 1);
else
    n = 0;
end
end
