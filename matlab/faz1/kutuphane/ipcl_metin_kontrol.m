function ipcl_metin_kontrol(str, ad)
%IPCL_METIN_KONTROL  (mrt library helper) Error unless str is a character
%   vector or a cell array of character vectors.
if ischar(str) && (isrow(str) || isempty(str))
    return;
end
if iscell(str)
    for k = 1:numel(str)
        if ~(ischar(str{k}) && (isrow(str{k}) || isempty(str{k})))
            error(['MATLAB:' ad ':MustBeCharCellArrayOrString'], ...
                'First argument must be text.');
        end
    end
    return;
end
error(['MATLAB:' ad ':MustBeCharCellArrayOrString'], 'First argument must be text.');
end
