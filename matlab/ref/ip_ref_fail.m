function c = ip_ref_fail(id, err)
%IP_REF_FAIL  Case record for a failure in the reference scripts' own
%   setup code (not a MATLAB reference result). Same fields as ip_ref_eval.
c = ip_ref_eval(id, 'deal', {[]});
c.ok = false;
c.out = [];
c.harness = true;
c.harnessmsg = sprintf('setup: %s (%s)', err.message, err.identifier);
if ~isempty(err.stack)
    c.harnessmsg = sprintf('%s at %s:%d', c.harnessmsg, err.stack(1).name, err.stack(1).line);
end
end
