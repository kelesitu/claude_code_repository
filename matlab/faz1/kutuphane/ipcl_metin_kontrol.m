function ipcl_metin_kontrol(str, ad)
%IPCL_METIN_KONTROL  (mrt library helper) Error unless str is a character
%   vector or a cell array of character vectors.
if ischar(str) && (isrow(str) || isempty(str))
    return;
end
if iscell(str)
    for k = 1:numel(str)
        if ~(ischar(str{k}) && (isrow(str{k}) || isempty(str{k})))
            hata();
        end
    end
    return;
end
hata();
end

function hata()
error('MATLAB:string:MustBeCharCellArrayOrString', ...
    'First argument must be a string array, character vector, or cell array of character vectors.');
end
