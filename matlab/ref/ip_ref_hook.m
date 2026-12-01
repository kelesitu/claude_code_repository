function h = ip_ref_hook(cmd, fn)
%IP_REF_HOOK  Optional check run by ip_ref_eval on every case (N4 mode).
%
%   ip_ref_hook('set', @fn)   ip_ref_eval calls fn(id, op, args, nout,
%                             ok, out, err, sec) after each case and skips
%                             the (slow) packing of inputs and outputs
%   ip_ref_hook('clear')      back to normal reference generation
%   h = ip_ref_hook()         current hook ([] if none)
%
%   The hook lives in this MATLAB process only (each parfor worker has its
%   own).

persistent H
if nargin >= 1
    switch cmd
        case 'set'
            H = fn;
        case 'clear'
            H = [];
        otherwise
            error('ip:ref:hook', 'unknown command %s', cmd);
    end
end
h = H;
end
