function L = ip_ref_section(L, id, fn)
%IP_REF_SECTION  Run a group of cases; a failure in its setup code is
%   recorded as one harness failure and the other groups still run.
try
    C = fn();
    L = [L, C];
catch err
    L{end+1} = ip_ref_fail(id, err);
end
end
