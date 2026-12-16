function ic = ipcl_secenek_ic(args, ad)
%IPCL_SECENEK_IC  (mrt library helper) The 'IgnoreCase' name-value option
%   of the text functions.
ic = false;
if mod(numel(args), 2) ~= 0
    error(['MATLAB:' ad ':KeyWithoutValue'], 'Expected a name-value pair.');
end
for k = 1:2:numel(args)
    if ~ischar(args{k}) || ~strcmpi(args{k}, 'IgnoreCase')
        error(['MATLAB:' ad ':ParameterMismatch'], 'Unknown parameter name.');
    end
    ic = logical(args{k + 1});
end
end
